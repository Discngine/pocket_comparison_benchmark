"""Explicit pocket around a ligand, computed locally with fpocket: the pocket definition of the benchmark.

Same command as 3decision (dng-3dec-backend-app, infrastructure/cli/fpocket/config/fpocket_cli.json, "explicit_cif"):
    fpocket -f <entry>.cif -r <residue number>:<residue code>:<chain code> -d -w cif -l 1
run on the mmCIF file of the RCSB entry (structures/) with the docker image IMAGE below, pinned by digest. The pocket
residues are the residues of pocket1_env_atm.cif, as 3decision stores them (author chain, author residue number +
insertion code).

Results are kept in cache/fpocket/<pdb>_<code>_<chain>_<number>/ (done.json: exit status, stdout = fpocket descriptors,
image digest, sha256 of the structure file; s_out/: fpocket files). A stored result is reused only if it was computed
with this image on this structure file; otherwise it is computed again.
"""
import gzip
import json
import os
import re
import shutil
import subprocess
import threading

import gemmi

from common import AA3, CACHE, align_map, cif_path, sha256_file, uniprot_sequence

# fpocket 4.2.4 (tag fpocket/fpocket:4.2.4 on 2026-12-04), pinned by its repository digest
IMAGE = "fpocket/fpocket@sha256:eb6d7b1f986762059a69f070d7f3888bb5e80284d0d1103f1c935d9100b455ea"
_LOCKS, _LOCKS_GUARD = {}, threading.Lock()
WORK = f"{CACHE}/fpocket"


def rkey(v):
    """Sort key of an author residue number with optional insertion code ('60A')."""
    return (int("".join(ch for ch in v if ch.isdigit() or ch == "-") or 0), v)




def kept_hetero():
    """fpocket's own list of hetero groups that it keeps as part of the receptor (cofactors such as HEM, FAD, NAD, H4B,
    metals, modified amino acids and nucleotides): ST_keep_hetatm in src/read_mmcif.c of the image. A ligand on this
    list is not removed before the pocket is computed, so it cannot be a reference ligand."""
    p = f"{WORK}/kept_hetero_{IMAGE.split(':')[1][:12]}.json"
    if not os.path.exists(p):
        src = subprocess.run(["docker", "run", "--rm", IMAGE, "cat", "/opt/fpocket/src/read_mmcif.c"], capture_output=True, text=True, check=True).stdout
        body = src[src.index("ST_keep_hetatm[] = {"):]
        names = sorted(set(re.findall(r'"([^"]+)"', body[:body.index("};")])))
        os.makedirs(WORK, exist_ok=True)
        with open(p, "w") as f:
            json.dump(names, f)
    return set(json.load(open(p)))


def kept_by_fpocket(comp):
    """fpocket compares the first three characters of the residue name with each name of the list."""
    return comp[:3] in kept_hetero()


def explicit_pocket(pdb, ligand):
    """ligand = 'CODE:CHAIN:NUMBER' (author chain and number). Returns a dict: status ('ok', 'no pocket', 'no structure
    file', 'fpocket exit N'), and for 'ok' residues [(chain, number+icode, residue name)], volume, drug_score."""
    comp, chain, num = ligand.split(":")
    d = f"{WORK}/{pdb.lower()}_{comp}_{chain}_{num}"
    row = dict(pdb=pdb.upper(), ligand=ligand, selection=f"{num}:{comp}:{chain}")
    done = f"{d}/done.json"
    p = cif_path(pdb, True)
    if p is None:
        return dict(row, status="no structure file")
    cif_sha = sha256_file(p)
    with _LOCKS_GUARD:
        lock = _LOCKS.setdefault(d, threading.Lock())
    with lock:
        return _explicit_pocket(d, done, p, cif_sha, row)


def _explicit_pocket(d, done, p, cif_sha, row):
    info = json.load(open(done)) if os.path.exists(done) else {}
    if info.get("image") != IMAGE or info.get("cif_sha256") != cif_sha:      # not computed, or with another image / file
        shutil.rmtree(d, ignore_errors=True)
        os.makedirs(d)
        with (gzip.open(p, "rb") if p.endswith(".gz") else open(p, "rb")) as f, open(f"{d}/s.cif", "wb") as g:
            shutil.copyfileobj(f, g)
        cmd = ["docker", "run", "--rm", "-u", f"{os.getuid()}:{os.getgid()}", "-v", f"{d}:/w", "-w", "/w", IMAGE,
               "fpocket", "-f", "s.cif", "-r", row["selection"], "-d", "-w", "cif", "-l", "1"]
        try:
            r = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
            info = dict(exit=r.returncode, stdout=r.stdout, stderr=r.stderr[-2000:])
        except subprocess.TimeoutExpired:
            info = dict(exit=-1, stdout="", stderr="timeout")
        os.remove(f"{d}/s.cif")
        info.update(image=IMAGE, cif_sha256=cif_sha)
        with open(done + ".tmp", "w") as f:
            json.dump(info, f)
        os.replace(done + ".tmp", done)
    info = json.load(open(done))
    env = f"{d}/s_out/pocket1_env_atm.cif"
    if info["exit"] != 0:
        return dict(row, status=f"fpocket exit {info['exit']}", note=info["stderr"][-200:].replace("\n", " "))
    if not os.path.exists(env):
        return dict(row, status="no pocket", note=info["stderr"][-200:].replace("\n", " "))
    lines = [x.split() for x in info["stdout"].strip().splitlines()]
    desc = dict(zip(lines[0], lines[1])) if len(lines) >= 2 and len(lines[0]) == len(lines[1]) else {}
    t = gemmi.cif.read(env).sole_block().find("_atom_site.", ["auth_asym_id", "auth_seq_id", "pdbx_PDB_ins_code", "label_comp_id"])
    res = sorted({(x[0], x[1] + (x[2] if x[2] not in ("?", ".") else ""), x[3]) for x in t}, key=lambda v: (v[0], rkey(v[1])))
    return dict(row, status="ok", residues=res, volume=float(desc.get("volume", "nan")), drug_score=float(desc.get("drug_score", "nan")),
                nb_asph=desc.get("nb_asph"))


def chain_residues(pocket, chain):
    """(numbers of the pocket residues on `chain`, sorted; number of pocket residues on other chains)."""
    if pocket.get("status") != "ok":
        return None, None
    own = sorted({n for c, n, _ in pocket["residues"] if c == chain}, key=rkey)
    return own, sum(c != chain for c, n, _ in pocket["residues"])


def polymer_residues(st, chain, numbers):
    """gemmi residues of the polymer of author chain `chain` for author numbers (+ insertion code), in the given order."""
    want = set(numbers)
    found = {}
    for ch in st[0]:
        if ch.name != chain:
            continue
        for r in ch.get_polymer():
            k = f"{r.seqid.num}{r.seqid.icode.strip()}"
            if k in want and k not in found:
                found[k] = r
    return [found[k] for k in numbers if k in found], [k for k in numbers if k not in found]


def uniprot_positions(st, residues, acc):
    """UniProt positions of gemmi residues of one entity (None where not aligned), by alignment of its SEQRES to `acc`."""
    if not residues:
        return []
    ent = st.get_entity_of(st[0].get_subchain(residues[0].subchain))
    amap, ident, span = align_map(uniprot_sequence(acc), gemmi.one_letter_code(ent.full_sequence))
    back = {s[0]: q for q, s in amap.items()}
    return [back.get(r.label_seq) for r in residues]


def differs_from_uniprot(residues, positions, acc):
    """Residues whose amino acid is not the one of the UniProt sequence at the aligned position, as 'K181>M181'
    (structure residue and author number > UniProt residue and position)."""
    seq = uniprot_sequence(acc)
    out = []
    for r, p in zip(residues, positions):
        if p is not None and AA3.get(r.name, "X") != seq[p - 1]:
            out.append(f"{AA3.get(r.name, 'X')}{r.seqid.num}{r.seqid.icode.strip()}>{seq[p - 1]}{p}")
    return out
