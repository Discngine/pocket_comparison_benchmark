"""Target pairs, step 6: per pair of targets, is the same drug-like ligand bound in both pockets in the PDB?
No structure is read.

Input : 02_same_protein_pockets/same_protein_pockets.tsv, column ligands: the components in contact with >= 3 pocket
        residues of each pocket of a target
        cache/wwpdb/components.cif.gz, cache/pdbe/cofactors.json (classes of the components: shared_code/ligand_classes.py)
Output: 03_target_pairs/intermediate/6_target_pdb_ligands.tsv   target, comp, n_pockets: the drug-like components bound in
                                                                the pockets of each target
        03_target_pairs/intermediate/6_shared_pdb_ligands.tsv   one row per unordered pair (a < b):
          a, b, shared_pdb_ligand, n_shared (pairs of components that are the same ligand), comp_a, comp_b, tanimoto
          (the pair of components with the highest Tanimoto, identical components first)

Rule: two targets share a PDB ligand if a drug-like component (ligand_classes.py: non-polymer, >= MIN_HEAVY heavy atoms,
not an additive, cofactor, nucleotide or lipid-like component) bound in a pocket of the one and a drug-like component
bound in a pocket of the other are the same ligand: the identical component, or Tanimoto >= TANIMOTO with the
fingerprint of step 2 (Morgan, radius RADIUS, BITS bits). This is the 'same ligand' of 05_same_ligand_pockets (set 4),
so that two targets cannot be decoys of each other here and hold the same ligand there.
"""
import importlib
import os
import sys

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ligand_classes import MIN_HEAVY, components  # noqa: E402, F401

s2 = importlib.import_module("2_shared_ligands")          # TANIMOTO, RADIUS, BITS
TANIMOTO, RADIUS, BITS = s2.TANIMOTO, s2.RADIUS, s2.BITS
OUT = f"{ROOT}/03_target_pairs/intermediate"


def main():
    C = components()
    C = C[C.ligand_class == "drug-like"].set_index("comp")
    S = pd.read_csv(f"{ROOT}/02_same_protein_pockets/same_protein_pockets.tsv", sep="\t", dtype=str, keep_default_na=False)
    rows = [(r.target, x.split(":")[0]) for r in S.itertuples() for x in r.ligands.split(",") if x and x.split(":")[0] in C.index]
    L = pd.DataFrame(rows, columns=["target", "comp"]).groupby(["target", "comp"]).size().rename("n_pockets").reset_index()
    L.to_csv(f"{OUT}/6_target_pdb_ligands.tsv", sep="\t", index=False)
    comps = sorted(set(L.comp))
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=BITS)
    fps = [gen.GetFingerprint(Chem.MolFromSmiles(C.smiles[c])) for c in comps]
    same = {}                                               # (comp, other comp) -> Tanimoto, for pairs that are the same ligand
    for i, c in enumerate(comps):
        sim = np.array(DataStructs.BulkTanimotoSimilarity(fps[i], fps))
        for j in np.where(sim >= TANIMOTO)[0]:
            same[(c, comps[j])] = 1.0 if i == j else round(float(sim[j]), 3)
    partner = {}
    for (c, d) in same:
        partner.setdefault(c, set()).add(d)
    of = L.groupby("target").comp.apply(set).to_dict()
    targets = sorted(pd.read_csv(f"{ROOT}/01_targets/reference_set.tsv", sep="\t", keep_default_na=False).accession)
    out = []
    for i, a in enumerate(targets):
        for b in targets[i + 1:]:
            hits = sorted(((c, d) for c in of.get(a, ()) for d in partner[c] & of.get(b, set())), key=lambda cd: (cd[0] != cd[1], -same[cd], cd))
            best = hits[0] if hits else ("", "")
            out.append(dict(a=a, b=b, shared_pdb_ligand=bool(hits), n_shared=len(hits), comp_a=best[0], comp_b=best[1], tanimoto=same.get(best, "")))
    D = pd.DataFrame(out)
    D.to_csv(f"{OUT}/6_shared_pdb_ligands.tsv", sep="\t", index=False)
    n = L.groupby("target").comp.nunique()
    print(f"6_target_pdb_ligands.tsv: {len(L)} (target, component) rows; {L.comp.nunique()} drug-like components (>= {MIN_HEAVY} heavy atoms) in the pockets of {len(n)} of {len(targets)} targets; "
          f"per target: median {int(n.median())}, max {n.max()}")
    sh = D[D.shared_pdb_ligand]
    print(f"6_shared_pdb_ligands.tsv: {len(D)} pairs; {len(sh)} share a PDB ligand ({int((sh.comp_a == sh.comp_b).sum())} through an identical component)")


if __name__ == "__main__":
    main()
