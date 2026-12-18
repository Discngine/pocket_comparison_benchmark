"""Target track 1: the DUD-E targets, straight from DUD-E.

Input : inputs/dude_targets.tsv   the 102 DUD-E target names (the DUD-E target list; nothing else)
        https://dude.docking.org/targets/<name>/pdb_blessed.txt, crystal_ligand.mol2, receptor.pdb (kept in cache/dude/<name>/)
Output: 01_targets/intermediate/1_dude_seeds.tsv one row per DUD-E target: PDB entry, the hetero group of that entry that is the DUD-E
                                  crystal ligand, the protein chain it binds, the UniProt accession of that chain

Nothing is chosen by hand:
  entry      the PDB code of DUD-E's pdb_blessed.txt (the structure DUD-E prepared); its accession is kept as
             dude_accession for comparison only.
  ligand     the non-polymer residue of the RCSB entry whose atoms lie on the DUD-E ligand atoms (mean distance of the
             DUD-E atoms to its atoms <= 1 A). DUD-E receptors are in the frame of the PDB entry; where they are not,
             the DUD-E receptor is first fitted on the entry (CA atoms with the same residue number and type, or paired
             by sequence alignment when the receptor file is renumbered).
  chain      the polymer chain with the most residues within 4.5 A of that residue.
  accession  the UniProt accession of that chain's entity (RCSB / SIFTS, else _struct_ref of the entry; an obsolete
             accession is replaced by its UniProt successors); with several, the one whose alignment covers the most
             contact residues, then the highest identity; if two accessions are equal on both, the target has no seed.
"""
import json
import os
import sys
import time

import importlib

import gemmi
import numpy as np
import pandas as pd
import requests

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "shared_code"))   # shared code
own_entities = importlib.import_module("3_drug_structures").own_entities
from common import CACHE, CONTACT, ROOT, align_map, cached, cif_path, current_accessions, entity_info, one, quality_ok, read_structure, residue_atoms, uniprot_sequence  # noqa: E402

OUT = f"{ROOT}/01_targets/intermediate"
DUDE = "https://dude.docking.org/targets"
MAX_LIG_DIST = 1.0


def fetch(name, fname):
    p = f"{CACHE}/dude/{name}/{fname}"
    if os.path.exists(p) and os.path.getsize(p) > 0:
        return p
    os.makedirs(os.path.dirname(p), exist_ok=True)
    for attempt in range(4):
        try:
            r = requests.get(f"{DUDE}/{name}/{fname}", timeout=120)
            r.raise_for_status()
            if r.text.lstrip().startswith("<"):
                raise requests.RequestException("html instead of a file")
            with open(p + ".tmp", "w") as f:
                f.write(r.text)
            os.replace(p + ".tmp", p)
            return p
        except requests.RequestException:
            time.sleep(5 * (attempt + 1))
    sys.exit(f"cannot fetch {name}/{fname} from DUD-E")


def mol2(path):
    name, xyz, sec = None, [], None
    lines = open(path, errors="replace").read().splitlines()
    for i, l in enumerate(lines):
        if l.startswith("@<TRIPOS>"):
            sec = l.strip()
            if sec == "@<TRIPOS>MOLECULE":
                name = lines[i + 1].strip()
            continue
        if sec == "@<TRIPOS>ATOM":
            p = l.split()
            if len(p) >= 6 and not p[5].upper().startswith("H"):
                xyz.append([float(p[2]), float(p[3]), float(p[4])])
    return name, np.array(xyz)


def receptor_ca(path):
    ca = {}
    for l in open(path, errors="replace"):
        if l.startswith("ATOM") and l[12:16].strip() == "CA":
            ca.setdefault((l[22:27].strip(), l[17:20].strip()), np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]))
    return ca


def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    U, s, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, qc - R @ pc


def place(lig, rec, model):
    """DUD-E ligand coordinates in the frame of the entry. Returns (coordinates, description) or (None, reason)."""
    allca = np.array([a.pos.tolist() for ch in model for r in ch.get_polymer() for a in [r.find_atom("CA", "*")] if a is not None])
    recxyz = np.array(list(rec.values()))
    if np.median(np.sqrt(((recxyz[:, None] - allca[None]) ** 2).sum(-1)).min(1)) < 0.5:
        return lig, "same"
    best = None
    for ch in model:        # fit on one chain at a time, keep the chain with the most fitted CA
        P, Q = [], []
        for r in ch.get_polymer():
            a = r.find_atom("CA", "*")
            k = (f"{r.seqid.num}{r.seqid.icode.strip()}", r.name)
            if a is not None and k in rec:
                P.append(rec[k]); Q.append(a.pos.tolist())
        if len(P) < 20:
            continue
        P, Q = np.array(P), np.array(Q)
        R, t = kabsch(P, Q)
        for _ in range(3):
            dd = np.sqrt((((P @ R.T + t) - Q) ** 2).sum(1))
            keep = dd < max(2.0, np.median(dd) * 2)
            R, t = kabsch(P[keep], Q[keep])
        rmsd = float(np.sqrt(((((P[keep] @ R.T + t) - Q[keep]) ** 2).sum(1)).mean()))
        if best is None or (int(keep.sum()), -rmsd) > (best[0], -best[1]):
            best = (int(keep.sum()), rmsd, R, t)
    how = "residue numbers"
    if best is None:
        # renumbered receptor: pair the CA atoms through a sequence alignment of the receptor with each chain
        how = "sequence alignment"
        rseq = "".join(one(k[1]) for k in rec)
        rxyz = list(rec.values())
        for ch in model:
            pol = [r for r in ch.get_polymer() if r.find_atom("CA", "*") is not None]
            if len(pol) < 20:
                continue
            amap, ident, _ = align_map("".join(one(r.name) for r in pol), rseq)
            if len(amap) < 20 or ident < 0.9:
                continue
            Q = np.array([pol[q - 1].find_atom("CA", "*").pos.tolist() for q in amap])
            P = np.array([rxyz[v[0] - 1] for v in amap.values()])
            R, t = kabsch(P, Q)
            for _ in range(3):
                dd = np.sqrt((((P @ R.T + t) - Q) ** 2).sum(1))
                keep = dd < max(2.0, np.median(dd) * 2)
                R, t = kabsch(P[keep], Q[keep])
            rmsd = float(np.sqrt(((((P[keep] @ R.T + t) - Q[keep]) ** 2).sum(1)).mean()))
            if best is None or (int(keep.sum()), -rmsd) > (best[0], -best[1]):
                best = (int(keep.sum()), rmsd, R, t)
    if best is None:
        return None, "DUD-E receptor cannot be fitted on the entry"
    return lig @ best[2].T + best[3], f"fitted by {how} ({best[0]} CA, {best[1]:.2f} A)"


def main():
    T = pd.read_csv(f"{ROOT}/inputs/dude_targets.tsv", sep="\t", dtype=str, keep_default_na=False)
    rows = []
    for t in T.itertuples():
        name, lig = mol2(fetch(t.dude, "crystal_ligand.mol2"))
        rec = receptor_ca(fetch(t.dude, "receptor.pdb"))
        blessed = open(fetch(t.dude, "pdb_blessed.txt")).read().split()
        pdb = blessed[1].upper()
        row = dict(dude=t.dude, pdb=pdb, dude_accession=blessed[0], dude_ligand_name=name, lig_atoms=len(lig))
        st = read_structure(pdb) if len(pdb) == 4 else None
        if st is None:
            rows.append(dict(row, status="no PDB entry")); continue
        st.remove_hydrogens()
        model = st[0]
        xyz, frame = place(lig, rec, model)
        if xyz is None:
            rows.append(dict(row, status=frame)); continue
        row["frame"] = frame
        # hetero group of the entry on the DUD-E ligand
        best = (None, 9e9, None)
        for ch in model:
            for res in ch:
                if res.het_flag == "H" and res.name != "HOH":
                    ra = residue_atoms(res)
                    if len(ra):
                        dm = float(np.sqrt(((ra[:, None] - xyz[None]) ** 2).sum(-1)).min(0).mean())
                        if dm < best[1]:
                            best = (f"{res.name}:{ch.name}:{res.seqid.num}", dm, res)
        row.update(ligand=best[0], ligand_dist=round(best[1], 2))
        if best[1] > MAX_LIG_DIST:
            rows.append(dict(row, status=f"no hetero group of the entry on the DUD-E ligand (closest {best[0]} at {best[1]:.1f} A: peptide or modified ligand)")); continue
        ent_type = st.get_entity_of(model.get_subchain(best[2].subchain)).entity_type
        if ent_type == gemmi.EntityType.Polymer:
            rows.append(dict(row, status="the DUD-E ligand is part of a polymer chain of the entry (peptide)")); continue
        la = residue_atoms(best[2])
        cont = {}
        for ch in model:
            for res in ch.get_polymer():
                ra = residue_atoms(res)
                if len(ra) and float(np.sqrt(((ra[:, None] - la[None]) ** 2).sum(-1)).min()) <= CONTACT:
                    cont.setdefault((ch.name, res.subchain), []).append(res)
        if not cont:
            rows.append(dict(row, status="ligand without protein contact")); continue
        (chain, sub), res = max(cont.items(), key=lambda kv: (len(kv[1]), kv[0]))
        total = sum(len(v) for v in cont.values())
        ent = st.get_entity_of(model.get_subchain(sub))
        eid = f"{pdb}_{ent.name}"
        info = entity_info([eid]).get(eid, {})
        if not info:
            rows.append(dict(row, status="entry is not a current PDB entry (obsolete at RCSB)")); continue
        accs = (info.get("rcsb_polymer_entity_container_identifiers") or {}).get("uniprot_ids") or []
        if not accs:        # no SIFTS mapping at RCSB: the accession the depositors gave in the entry (_struct_ref)
            ref = gemmi.cif.read(cif_path(pdb)).sole_block().find("_struct_ref.", ["db_name", "pdbx_db_accession", "entity_id"])
            accs = sorted({x[1] for x in ref if x[0].upper() in ("UNP", "UNIPROT") and x[2] == ent.name and x[1] not in ("?", ".")})
            row["accession_from"] = "_struct_ref of the entry (no SIFTS mapping)"
        seq = gemmi.one_letter_code(ent.full_sequence)
        scored = []
        for a0 in accs:
            for a in current_accessions(a0):
                amap, ident, _ = align_map(uniprot_sequence(a), seq)
                aligned = {s[0] for s in amap.values()}
                scored.append((sum(r.label_seq in aligned for r in res), round(ident, 3), len(own_entities(a)), a))
                if a != a0:
                    row["accession_from"] = f"{row.get('accession_from', '')}; {a0} is obsolete, replaced in UniProt".strip("; ")
        scored.sort(key=lambda v: (-v[0], -v[1], -v[2], v[3]))
        ei = ((info.get("entry") or {}).get("rcsb_entry_info") or {})
        row.update(method=ei.get("experimental_method"), resolution=(ei.get("resolution_combined") or [None])[0])
        if not quality_ok(row["method"], row["resolution"]):
            rows.append(dict(row, status=f"entry fails the quality rule ({row['method']}, {row['resolution']} A)")); continue
        row.update(auth_chain=chain, label_chain=sub, entity=eid, n_contact=len(res), n_contact_other_chains=total - len(res),
                   interface_frac=round((total - len(res)) / total, 2), accessions_of_entity=",".join(accs),
                   contact_auth_res=json.dumps([f"{r.seqid.num}{r.seqid.icode.strip()}" for r in res]))
        if not scored:
            rows.append(dict(row, status="chain without UniProt accession")); continue
        if len(scored) > 1 and scored[0][:2] == scored[1][:2]:      # two UniProt entries fit the chain equally well
            rows.append(dict(row, status=f"accession not unique ({scored[0][3]} and {scored[1][3]} fit the chain equally)")); continue
        rows.append(dict(row, accession=scored[0][3], status="ok"))
    D = pd.DataFrame(rows)
    D.to_csv(f"{OUT}/1_dude_seeds.tsv", sep="\t", index=False)
    print(f"DUD-E targets: {len(D)}; seed found: {int((D.status == 'ok').sum())}; accessions: {D.accession.nunique()}")
    for r in D[D.status != "ok"].itertuples():
        print(f"  {r.dude} {r.pdb}: {r.status}")
    dup = D[D.status == "ok"][D[D.status == "ok"].accession.duplicated(keep=False)]
    if len(dup):
        print("  several DUD-E targets on one accession:", dup.groupby("accession").dude.apply(list).to_dict())


if __name__ == "__main__":
    main()
