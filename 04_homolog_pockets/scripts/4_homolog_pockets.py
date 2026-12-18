"""Homolog pockets, step 4: the final table of homolog pockets. One chain per conformation of an entry; nothing else
is chosen.

Input : 04_homolog_pockets/intermediate/3_pockets_in_structures.tsv, 3_pocket_ca.npz, 2_homolog_entities.tsv
Output: 04_homolog_pockets/homolog_pockets.tsv, one row per pocket = (target, chain of a homolog):
          target           the target whose reference pocket was mapped onto this chain
          pocket           <pdb>_<label_chain>; the same chain can be a pocket for several targets, with other
                           residues, so a pocket is identified by (target, pocket)
          protein          UniProt accession of the homolog
          pdb, label_chain, auth_chain
          residues         the mapped pocket residues, author numbering, in the order of the target's reference
                           pocket ('-' = residue not modelled)
          mapped_pocket    their amino acids;  pocket_identity: fraction identical to the target's pocket
          seq_identity, evalue     of the homolog entity against the target (step 2 / step 1)
          complete         True: every pocket residue modelled with all heavy atoms

Chains of one entry, as in 02_same_protein_pockets step 4: taken in order (complete pockets first, then by
label_asym_id: shorter names first, then alphabetical); a chain is kept if its distance to every chain already kept
from that entry for that target is >= SAME_CONFORMATION (mean absolute difference of the pocket CA-CA distance
matrices, over the residues modelled in both).
"""
import importlib
import json
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
sys.path.insert(0, f"{ROOT}/02_same_protein_pockets/scripts")
from common import read_tsv  # noqa: E402

conf = importlib.import_module("4_conformations")          # distances(), SAME_CONFORMATION of stage 2
HERE = f"{ROOT}/04_homolog_pockets"


def main():
    D = read_tsv(f"{HERE}/intermediate/3_pockets_in_structures.tsv", text=("label_chain", "auth_chain", "auth_res", "ligands", "pocket_seq"))
    D = D[D.status.isin(["ok", "ok, partial"])].copy()
    D["complete"] = D.status == "ok"
    D["o1"], D["o2"] = ~D.complete, D.label_chain.str.len()
    D = D.sort_values(["target", "pdb", "o1", "o2", "label_chain"]).reset_index(drop=True)
    ca = np.load(f"{HERE}/intermediate/3_pocket_ca.npz")
    keep = np.ones(len(D), bool)
    for (target, pdb), g in D.groupby(["target", "pdb"], sort=False):
        if len(g) == 1:
            continue
        m = conf.distances([ca[f"{target}|{pdb}|{c}"] for c in g.label_chain])
        kept = []
        for k, i in enumerate(g.index):
            if kept and min(m[k, j] for j in kept) < conf.SAME_CONFORMATION:
                keep[i] = False
            else:
                kept.append(k)
    n_all = len(D)
    D = D[keep]
    E = pd.read_csv(f"{HERE}/intermediate/2_homolog_entities.tsv", sep="\t", keep_default_na=False)
    E = E[E.status == "ok"].set_index(["target", "entity"])[["protein", "seq_identity", "pocket_identity", "evalue"]]
    D = D.join(E, on=["target", "entity"])
    assert D.protein.notna().all()
    D["pocket"] = D.pdb + "_" + D.label_chain
    D["residues"] = [",".join("-" if x is None else x for x in json.loads(r)) for r in D.auth_res]
    D = D.rename(columns={"pocket_seq": "mapped_pocket"})
    cols = ["target", "pocket", "protein", "pdb", "label_chain", "auth_chain", "residues", "mapped_pocket", "pocket_identity", "seq_identity", "evalue", "complete"]
    D = D.sort_values(["target", "pocket"])[cols]
    assert not D.duplicated(["target", "pocket"]).any()
    D.to_csv(f"{HERE}/homolog_pockets.tsv", sep="\t", index=False)
    n = D.groupby("target").size()
    pi = D.pocket_identity.astype(float)
    print(f"homolog_pockets.tsv: {len(D)} pockets ({n_all - len(D)} chains repeat the conformation of another chain of their entry); "
          f"{D.pdb.nunique()} entries, {D.protein.nunique()} proteins, {D.target.nunique()} targets; {int(D.complete.sum())} complete")
    print(f"  pockets per target: min {n.min()}, median {int(n.median())}, max {n.max()}")
    print(f"  pocket identity to the target: 1.0: {int((pi == 1).sum())}, 0.9-1: {int(((pi >= .9) & (pi < 1)).sum())}, 0.7-0.9: {int(((pi >= .7) & (pi < .9)).sum())}, "
          f"0.5-0.7: {int(((pi >= .5) & (pi < .7)).sum())}, below 0.5: {int((pi < .5).sum())}")


if __name__ == "__main__":
    main()
