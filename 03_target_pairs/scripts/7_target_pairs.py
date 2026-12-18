"""Target pairs, step 7: one label for every pair of targets. Combines steps 2-6; measures nothing new.

Input : 03_target_pairs/intermediate/2_shared_ligands.tsv, 3_ecod_domains.tsv, 4_sequence_similarity.tsv,
        5_site_correspondence.tsv, 6_shared_pdb_ligands.tsv
Output: 03_target_pairs/target_pairs.tsv, one row per ordered pair (target, other); the relation is symmetric, both
        directions are written so that the rows of one target can be read directly:
          target, other        UniProt accessions
          label                'similar', 'decoy' or 'excluded'
          reason               why (see below)
          same_ecod_group      the pocket domains share an ECOD X group (main or second group)
          site_overlap         for pairs of the same group: smaller of the two pocket overlap fractions of step 5
          sequence_related     E-value <= 0.001 (step 4);  sequence_evalue: that E-value
          shared_ligand        a pair of ChEMBL actives with Tanimoto >= 0.9 (step 2);  max_tanimoto, n_identical
          shared_pdb_ligand    the same drug-like ligand is bound in a pocket of both targets in the PDB (step 6)
          no_chembl_data       one of the two targets has no ChEMBL actives: the ChEMBL test could not link them
          no_ecod              one of the two targets is not in ECOD: the group test cannot be applied

Labels:
  similar    same ECOD group and same site (site_overlap >= the threshold of step 5)
  decoy      both in ECOD, different ECOD group, not sequence-related, no shared ChEMBL ligand, no shared PDB ligand
  excluded   everything else; neither positive nor decoy. reason is the first that applies of:
             'same ECOD group, other site' / 'sequence-related, other ECOD group' / 'shared ligand' (ChEMBL) /
             'shared PDB ligand' / 'not in ECOD'
"""
import os

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
HERE = f"{ROOT}/03_target_pairs"


def main():
    L = pd.read_csv(f"{HERE}/intermediate/2_shared_ligands.tsv", sep="\t")
    Q = pd.read_csv(f"{HERE}/intermediate/4_sequence_similarity.tsv", sep="\t")
    S = pd.read_csv(f"{HERE}/intermediate/5_site_correspondence.tsv", sep="\t")
    E = pd.read_csv(f"{HERE}/intermediate/3_ecod_domains.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("accession")
    B = pd.read_csv(f"{HERE}/intermediate/6_shared_pdb_ligands.tsv", sep="\t", keep_default_na=False)
    D = L.merge(Q[["a", "b", "evalue", "sequence_related"]], on=["a", "b"], validate="1:1").merge(S[["a", "b", "frac_a", "frac_b", "same_site"]], on=["a", "b"], how="left", validate="1:1")
    D = D.merge(B[["a", "b", "shared_pdb_ligand"]], on=["a", "b"], validate="1:1")
    assert len(D) == len(L) == len(Q) == len(B) and D.shared_pdb_ligand.dtype == bool and S.same_site.notna().all()
    D["same_ecod_group"] = D.same_site.notna()
    D["site_overlap"] = D[["frac_a", "frac_b"]].min(axis=1)
    D["no_chembl_data"] = (D.n_a == 0) | (D.n_b == 0)
    D["no_ecod"] = [E.source[a] == "none" or E.source[b] == "none" for a, b in zip(D.a, D.b)]
    same_site = D.same_site.fillna(False).astype(bool)
    cond = [D.same_ecod_group & same_site, D.same_ecod_group, D.sequence_related, D.shared_ligand, D.shared_pdb_ligand, D.no_ecod]
    D["label"] = np.select(cond, ["similar"] + ["excluded"] * 5, "decoy")
    D["reason"] = np.select(cond, ["same ECOD group, same site", "same ECOD group, other site", "sequence-related, other ECOD group", "shared ligand", "shared PDB ligand", "not in ECOD"],
                            "other ECOD group, not sequence-related, no shared ligand")
    D = D.rename(columns={"evalue": "sequence_evalue", "n_identical": "n_identical_compounds"})
    cols = ["label", "reason", "same_ecod_group", "site_overlap", "sequence_related", "sequence_evalue", "shared_ligand", "max_tanimoto", "n_identical_compounds", "shared_pdb_ligand", "no_chembl_data", "no_ecod"]
    both = pd.concat([D.rename(columns={"a": "target", "b": "other"}), D.rename(columns={"b": "target", "a": "other"})])[["target", "other"] + cols]
    both = both.sort_values(["target", "other"])
    assert len(both) == 204 * 203 and not both.duplicated(["target", "other"]).any()
    both.to_csv(f"{HERE}/target_pairs.tsv", sep="\t", index=False)

    P = pd.read_csv(f"{ROOT}/02_same_protein_pockets/same_protein_pockets.tsv", sep="\t", usecols=["target"]).target.value_counts()
    print(f"target_pairs.tsv: {len(both)} ordered pairs ({len(D)} unordered) of 204 targets")
    print("  unordered pairs by label and reason:")
    for (lab, why), n in D.groupby(["label", "reason"]).size().sort_values(ascending=False).items():
        print(f"    {lab:9s} {n:6d}  {why}")
    dec = both[both.label == "decoy"]
    nt, npk = dec.groupby("target").size().reindex(P.index, fill_value=0), dec.groupby("target").other.apply(lambda o: int(P[o].sum())).reindex(P.index, fill_value=0)
    sim = both[both.label == "similar"].groupby("target").size().reindex(P.index, fill_value=0)
    print(f"  decoy targets per target: min {nt.min()}, median {int(nt.median())}, max {nt.max()}; decoy pockets per target: min {npk.min()}, median {int(npk.median())}, max {npk.max()}")
    print(f"  similar targets per target: median {int(sim.median())}, max {sim.max()}; targets with none: {int((sim == 0).sum())}")
    print(f"  decoy pairs decided without ChEMBL data on one side: {int((D.label.eq('decoy') & D.no_chembl_data).sum())}; without ECOD: {int((D.label.eq('decoy') & D.no_ecod).sum())}")


if __name__ == "__main__":
    main()
