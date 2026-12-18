"""Same-ligand pockets, step 1: the drug-like ligands bound in the pockets of the targets. No structure is read.

Input : 02_same_protein_pockets/same_protein_pockets.tsv (column ligands: components in contact with >= 3 pocket residues)
        cache/wwpdb/components.cif.gz     wwPDB chemical component dictionary (downloaded if absent)
        cache/pdbe/cofactors.json   PDBe list of cofactor-like components (downloaded if absent)
Output: 05_same_ligand_pockets/intermediate/1_components.tsv      every PDB component: comp, type, n_heavy, smiles, ligand_class
        05_same_ligand_pockets/intermediate/1_target_ligands.tsv  one row per (target, pocket, drug-like component):
                                                                  target, pdb, label_chain, comp, n_pocket_contacts

ligand_class of a component: shared_code/ligand_classes.py (drug-like = non-polymer, >= MIN_HEAVY heavy atoms, not an
additive, cofactor, nucleotide or lipid-like component). Only drug-like components are used in this stage.
"""
import os
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
from ligand_classes import MIN_HEAVY, components  # noqa: E402, F401

OUT = f"{ROOT}/05_same_ligand_pockets/intermediate"

def main():
    os.makedirs(OUT, exist_ok=True)
    C = components()
    C.to_csv(f"{OUT}/1_components.tsv", sep="\t", index=False)
    print(f"1_components.tsv: {len(C)} components; ligand_class {C.ligand_class.value_counts().to_dict()}")
    cls = dict(zip(C.comp, C.ligand_class))
    S = pd.read_csv(f"{ROOT}/02_same_protein_pockets/same_protein_pockets.tsv", sep="\t", dtype=str, keep_default_na=False)
    rows = [dict(target=r.target, pdb=r.pdb, label_chain=r.label_chain, comp=x.split(":")[0], n_pocket_contacts=int(x.split(":")[1]))
            for r in S.itertuples() for x in r.ligands.split(",") if x]
    L = pd.DataFrame(rows)
    L["ligand_class"] = [("peptide" if c == "PEPTIDE" else cls.get(c, "not in the dictionary")) for c in L.comp]
    print(f"components in contact with a pocket of a target: {len(L)} (pocket, component) rows, {L.comp.nunique()} components")
    print("  by class (rows / components):", {k: (int(v), L[L.ligand_class == k].comp.nunique()) for k, v in L.ligand_class.value_counts().items()})
    D = L[L.ligand_class == "drug-like"].drop(columns="ligand_class").sort_values(["target", "comp", "pdb", "label_chain"])
    D.to_csv(f"{OUT}/1_target_ligands.tsv", sep="\t", index=False)
    n = D.groupby("target").comp.nunique()
    print(f"1_target_ligands.tsv: {len(D)} rows; {D.comp.nunique()} drug-like components, {len(D.drop_duplicates(['target', 'comp']))} (target, component) pairs, "
          f"{D.target.nunique()} targets; components per target: median {int(n.median())}, max {n.max()}")
    print(f"  components bound to more than one target: {int((D.groupby('comp').target.nunique() > 1).sum())}")


if __name__ == "__main__":
    main()
