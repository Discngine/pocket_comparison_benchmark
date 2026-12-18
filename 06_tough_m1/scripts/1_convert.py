"""TOUGH-M1, step 1: the published TOUGH-M1 data set in the file formats of this benchmark. Nothing is added or dropped.

Source: Govindaraj & Brylinski, BMC Bioinformatics 19:91 (2018); data doi:10.7910/DVN/L7H7JJ (CC0), pair lists from the
        authors' OSF project (links as in the DeeplyTough downloader). Kept in cache/tough_m1/ (downloaded if absent).
Input : cache/tough_m1/TOUGH-M1_dataset.tar.gz        per entry <code5>/<code5>.pdb, .fpocket, <code5>00.sdf, <code5>00.pdb
        cache/tough_m1/TOUGH-M1_{pocket,positive,negative}.list
Output: 06_tough_m1/tough_m1_pockets.tsv     one row per TOUGH-M1 entry: pocket (name), code5 (TOUGH-M1 id = PDB id +
                                             chain), fpocket_pocket, n_residues, residues (numbers in the structure
                                             file), pocket_seq, ligand_smiles
        06_tough_m1/tough_m1_pairs.tsv.gz    every line of the positive list (label active) and of the negative list
                                             (label decoy), in the listed order and orientation: query, pocket, label,
                                             and the three numbers of the list (seq_identity, tm_score, ligand_tanimoto)
        structures_tough_m1/<name>.cif.gz one mmCIF per entry: the TOUGH-M1 protein chain and its ligand
        06_tough_m1/intermediate/1_pocket_check.tsv   comparison of the pocket residues with the files' own lists

Rules
 1 Pocket of an entry = the fpocket pocket named in TOUGH-M1_pocket.list. Its residues = the residues with a heavy
   atom within (radius + TOL) of the centre of one of its alpha spheres (the STP pseudo-atoms of <code5>.fpocket whose
   residue number is the pocket number; radius = last column). These are fpocket's pocket atoms; TOL absorbs the
   rounding of the files. Compared with the residue list of the "POCKET N" line of the same file in 1_pocket_check.tsv.
 2 Structure: the protein file is one chain numbered 1..n without gaps. The mmCIF holds it as polymer entity 1
   (label_asym A, label_seq = residue number, author chain = the TOUGH chain letter) and the ligand (<code5>00.sdf;
   atom names of <code5>00.pdb) as non-polymer entity 2 (label_asym B), with its bonds in _chem_comp_bond. The
   component id of the ligand is the pocket name in upper case, which no PDB component has.
 3 Name of a pocket = "t" + 3 base-36 digits in the order of TOUGH-M1_pocket.list (t000 = first entry). A PDB id starts
   with a digit, so a name can never be mistaken for a PDB entry of the other sets.
Usage: 1_convert.py [processes]
"""
import gzip
import hashlib
import os
import sys
import tarfile
from multiprocessing import Pool

import gemmi
import numpy as np
import pandas as pd
import requests
from rdkit import Chem, RDLogger
from scipy.spatial import cKDTree

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
from common import AA3, CACHE  # noqa: E402

RDLogger.DisableLog("rdApp.*")
SRC = f"{CACHE}/tough_m1"
DATA = f"{SRC}/TOUGH-M1_dataset"
HERE = f"{ROOT}/06_tough_m1"
URLS = {"TOUGH-M1_dataset.tar.gz": "https://dataverse.harvard.edu/api/access/datafile/3020306", "TOUGH-M1_pocket.list": "https://osf.io/tmgne/download",
        "TOUGH-M1_positive.list": "https://osf.io/6dn5s/download", "TOUGH-M1_negative.list": "https://osf.io/3aypv/download"}
MD5_DATASET = "42c35ac0c17d819e35446954ffb519c5"      # checksum given by the repository
TOL = 0.1
B36 = "0123456789abcdefghijklmnopqrstuvwxyz"
LISTCOLS = ["query", "pocket", "seq_identity", "tm_score", "ligand_tanimoto"]


def name_of(i):
    return "t" + B36[i // 1296] + B36[i // 36 % 36] + B36[i % 36]


def fetch():
    os.makedirs(SRC, exist_ok=True)
    for f, url in URLS.items():
        if not os.path.exists(f"{SRC}/{f}"):
            with requests.get(url, timeout=3600, stream=True) as r, open(f"{SRC}/{f}.tmp", "wb") as out:
                r.raise_for_status()
                for part in r.iter_content(1 << 20):
                    out.write(part)
            os.replace(f"{SRC}/{f}.tmp", f"{SRC}/{f}")
    h = hashlib.md5()
    with open(f"{SRC}/TOUGH-M1_dataset.tar.gz", "rb") as f:
        for part in iter(lambda: f.read(1 << 20), b""):
            h.update(part)
    assert h.hexdigest() == MD5_DATASET, "TOUGH-M1_dataset.tar.gz is not the published file"
    if not os.path.isdir(DATA):
        with tarfile.open(f"{SRC}/TOUGH-M1_dataset.tar.gz") as t:
            t.extractall(SRC, filter="data")


def read_fpocket(path, pk):
    sph, line = [], None
    for ln in open(path):
        if ln.startswith(("ATOM", "HETATM")) and ln[17:20] == "STP" and int(ln[22:26]) == pk:
            sph.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54]), float(ln.split()[-1])])
        elif ln.startswith("POCKET") and int(ln.split()[1]) == pk:
            line = sorted(int(x) for x in ln.split()[2:])
    return np.array(sph).reshape(-1, 4), line


def build_entry(job):
    i, code, pk = job
    name = name_of(i)
    comp = name.upper()
    d = f"{DATA}/{code}"
    st = gemmi.read_structure(f"{d}/{code}.pdb")
    st.remove_hydrogens()
    assert len(st[0]) == 1, code
    chain = st[0][0]
    nums = [r.seqid.num for r in chain]
    assert nums == list(range(1, len(nums) + 1)) and all(r.seqid.icode == " " for r in chain), code
    sph, line = read_fpocket(f"{d}/{code}.fpocket", pk)
    assert len(sph), code
    atoms = [(r.seqid.num, a.pos) for r in chain for a in r]
    xyz = np.array([[p.x, p.y, p.z] for _, p in atoms])
    rn = np.array([n for n, _ in atoms])
    tree = cKDTree(xyz)
    hit = set()
    for s in sph:
        hit.update(rn[tree.query_ball_point(s[:3], s[3] + TOL)])
    res = sorted(int(x) for x in hit)
    # ligand: SDF (coordinates, bonds, charges) with the atom names of <code5>00.pdb when the two files agree
    mol = Chem.MolFromMolFile(f"{d}/{code}00.sdf", sanitize=False, removeHs=False)
    sdf_smiles = ""
    for ln in open(f"{d}/{code}00.sdf").read().split("<SMILES_CANONICAL>")[1:2]:
        sdf_smiles = ln.split("\n")[1].strip()
    pdb_atoms = [ln for ln in open(f"{d}/{code}00.pdb") if ln.startswith(("ATOM", "HETATM"))]
    names = [ln[12:16].strip() for ln in pdb_atoms]
    pxyz = np.array([[float(ln[30:38]), float(ln[38:46]), float(ln[46:54])] for ln in pdb_atoms])
    conf = mol.GetConformer()
    lxyz = np.array([list(conf.GetAtomPosition(k)) for k in range(mol.GetNumAtoms())])
    same = len(names) == mol.GetNumAtoms() and np.abs(pxyz - lxyz).max() < 0.002
    if not same or len(set(names)) != len(names) or any(len(n) == 0 or len(n) > 4 for n in names):
        names = [f"{a.GetSymbol().upper()}{k + 1}" for k, a in enumerate(mol.GetAtoms())]
    try:
        m2 = Chem.Mol(mol)
        Chem.SanitizeMol(m2)
        smiles = Chem.MolToSmiles(Chem.RemoveHs(m2))
    except Exception:
        smiles = sdf_smiles                 # the SMILES the SDF itself carries, when RDKit cannot read the molecule
    ns = gemmi.Structure()
    ns.name = comp
    ns.add_model(gemmi.Model("1"))
    ch = ns[0].add_chain(gemmi.Chain(chain.name))
    for r in chain:
        r2 = gemmi.Residue()
        r2.name, r2.seqid, r2.het_flag, r2.subchain, r2.entity_type, r2.label_seq = r.name, r.seqid, "A", "A", gemmi.EntityType.Polymer, r.seqid.num
        for a in r:
            r2.add_atom(a)
        ch.add_residue(r2)
    lig = gemmi.Residue()
    lig.name, lig.seqid, lig.het_flag, lig.subchain, lig.entity_type = comp, gemmi.SeqId(len(nums) + 1, " "), "H", "B", gemmi.EntityType.NonPolymer
    for k, a in enumerate(mol.GetAtoms()):
        at = gemmi.Atom()
        at.name, at.element, at.pos = names[k], gemmi.Element(a.GetSymbol()), gemmi.Position(*lxyz[k])
        at.occ, at.b_iso, at.charge = 1.0, 0.0, a.GetFormalCharge()
        lig.add_atom(at)
    ch.add_residue(lig)
    e1 = gemmi.Entity("1")
    e1.entity_type, e1.polymer_type, e1.subchains, e1.full_sequence = gemmi.EntityType.Polymer, gemmi.PolymerType.PeptideL, ["A"], [r.name for r in chain]
    e2 = gemmi.Entity("2")
    e2.entity_type, e2.subchains = gemmi.EntityType.NonPolymer, ["B"]
    ns.entities.append(e1)
    ns.entities.append(e2)
    doc = ns.make_mmcif_document()
    block = doc.sole_block()
    for cat in ("_cell.", "_symmetry."):
        block.find_mmcif_category(cat).erase()
    order = {Chem.BondType.SINGLE: "SING", Chem.BondType.DOUBLE: "DOUB", Chem.BondType.TRIPLE: "TRIP", Chem.BondType.AROMATIC: "AROM"}
    bl = block.init_loop("_chem_comp_bond.", ["comp_id", "atom_id_1", "atom_id_2", "value_order", "pdbx_ordinal"])
    for k, b in enumerate(mol.GetBonds(), 1):
        bl.add_row([comp, gemmi.cif.quote(names[b.GetBeginAtomIdx()]), gemmi.cif.quote(names[b.GetEndAtomIdx()]), order.get(b.GetBondType(), "SING"), str(k)])
    p = f"{ROOT}/structures_tough_m1/{name}.cif.gz"
    with gzip.GzipFile(p + ".tmp", "wb", mtime=0) as f:
        f.write(doc.as_string().encode())
    os.replace(p + ".tmp", p)
    seq = {r.seqid.num: r.name for r in chain}
    return dict(pocket=name, code5=code, fpocket_pocket=pk, n_residues=len(res), residues=",".join(map(str, res)), pocket_seq="".join(AA3.get(seq[x], "X") for x in res),
                ligand_smiles=smiles, same_as_pocket_line=line is not None and set(res) == set(line),
                jaccard_pocket_line=round(len(set(res) & set(line)) / len(set(res) | set(line)), 4) if line else np.nan)


def main():
    fetch()
    K = pd.read_csv(f"{SRC}/TOUGH-M1_pocket.list", sep=r"\s+", header=None, names=["code5", "pocket", "score"])
    assert K.code5.is_unique and list(K.code5) == sorted(K.code5)
    A = pd.concat([pd.read_csv(f"{SRC}/TOUGH-M1_{k}.list", sep=r"\s+", header=None, names=LISTCOLS).assign(label=lab) for k, lab in (("positive", "active"), ("negative", "decoy"))], ignore_index=True)
    assert not A.duplicated(["query", "pocket"]).any() and (A["query"] != A["pocket"]).all() and set(A["query"]) | set(A["pocket"]) <= set(K.code5)
    os.makedirs(f"{ROOT}/structures_tough_m1", exist_ok=True)
    os.makedirs(f"{HERE}/intermediate", exist_ok=True)
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as pool:
        P = pd.DataFrame(pool.imap(build_entry, [(i, r.code5, int(r.pocket)) for i, r in enumerate(K.itertuples())], chunksize=20))
    P[["pocket", "code5", "same_as_pocket_line", "jaccard_pocket_line"]].to_csv(f"{HERE}/intermediate/1_pocket_check.tsv", sep="\t", index=False)
    P[["pocket", "code5", "fpocket_pocket", "n_residues", "residues", "pocket_seq", "ligand_smiles"]].to_csv(f"{HERE}/tough_m1_pockets.tsv", sep="\t", index=False)
    name = dict(zip(P.code5, P.pocket))
    A["query"], A["pocket"] = A["query"].map(name), A["pocket"].map(name)
    A[["query", "pocket", "label", "seq_identity", "tm_score", "ligand_tanimoto"]].to_csv(f"{HERE}/tough_m1_pairs.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
    print(f"tough_m1_pockets.tsv: {len(P)} pockets; residues per pocket: median {int(P.n_residues.median())}, min {P.n_residues.min()}, max {P.n_residues.max()}")
    print(f"  identical to the POCKET line of the .fpocket file: {int(P.same_as_pocket_line.sum())} ({P.same_as_pocket_line.mean():.1%}); Jaccard >= 0.9: {(P.jaccard_pocket_line >= .9).mean():.2%}; minimum {P.jaccard_pocket_line.min()}")
    print(f"tough_m1_pairs.tsv.gz: {len(A)} pairs = {int((A.label == 'active').sum())} active + {int((A.label == 'decoy').sum())} decoy; {A['query'].nunique()} queries")
    lt = A.ligand_tanimoto
    print(f"  ligand Tanimoto of the list: active min {lt[A.label == 'active'].min()}, decoy max {lt[A.label == 'decoy'].max()}")


if __name__ == "__main__":
    main()
