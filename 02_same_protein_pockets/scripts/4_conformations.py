"""Set 1, step 4: one chain per conformation of an entry, then conformational clusters of each target's pockets.

Input : 02_same_protein_pockets/intermediate/3_pockets_in_structures.tsv (rows with status ok), 3_pocket_ca.npz,
        01_targets/reference_set.tsv
Output: 02_same_protein_pockets/intermediate/4_conformations.tsv, one row per ok chain:
          target, pdb, label_chain, auth_chain, auth_res, ligands, n_not_modelled, n_incomplete     as in step 3
          complete           True: every pocket residue modelled with all heavy atoms; False: 'ok, partial' of step 3
          is_reference       this chain is the reference pocket of the target
          kept               False if the chain repeats the conformation of an earlier chain of the same entry
          same_as            that earlier chain (label_chain), for a chain that is not kept
          cluster_<cut>      conformational cluster of the target (1 = largest), for each cut-off in CUTS
          rep_<cut>          True for the representative of the cluster
        02_same_protein_pockets/intermediate/4_dendrograms.npz, per target (kept chains only):
          '<target>|leaves'     '<pdb>|<label_chain>' of each pocket, in the order used by the two arrays below
          '<target>|distances'  condensed distance matrix (scipy pdist order), A
          '<target>|linkage'    scipy linkage matrix of the average-linkage tree (empty for a single pocket);
                                scipy.cluster.hierarchy.dendrogram draws it, fcluster cuts it at any distance

Distance between two pockets of a target (the metric of the original benchmark): mean absolute difference of their
CA-CA distance matrices, in A, over the pocket residues that are modelled in both. No sequence term: all pockets of a target are identical in
residues.
Chains of one entry: taken in order (the reference chain first, then complete pockets before partial ones, then by
label_asym_id: shorter names first, then alphabetical); a chain is kept if its distance to every chain already kept from that entry is >= SAME_CONFORMATION,
otherwise it is a repeat of the closest kept chain.
Clusters: average-linkage hierarchical clustering of the kept chains of a target, cut at each value of CUTS.
Representative of a cluster: the reference chain if it is a member, otherwise the member with the smallest mean
distance to the members, taken among the complete pockets when the cluster has one (ties: PDB code, then chain).
"""
import os
import sys

import numpy as np
import pandas as pd
import scipy.cluster.hierarchy as hier
from scipy.spatial.distance import cdist, squareform

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = f"{ROOT}/02_same_protein_pockets/intermediate"
SAME_CONFORMATION = 0.5          # A: chains of one entry closer than this are one conformation
CUTS = (0.5, 1.0)                # A: cut-offs of the clustering (both written until one is fixed)


def distances(cas):
    d = np.array([cdist(c, c) for c in cas], dtype=np.float32)      # NaN where a residue is not modelled
    m = np.zeros((len(d), len(d)), dtype=np.float32)
    for i in range(len(d)):
        m[i] = np.nanmean(np.abs(d - d[i]), axis=(1, 2))            # over the residue pairs modelled in both pockets
    m = (m + m.T) / 2
    np.fill_diagonal(m, 0)
    return m


def main():
    D = pd.read_csv(f"{OUT}/3_pockets_in_structures.tsv", sep="\t", dtype={"label_chain": str, "auth_chain": str, "ligands": str}, keep_default_na=False)
    D = D[D.status.isin(["ok", "ok, partial"])][["target", "pdb", "label_chain", "auth_chain", "status", "n_not_modelled", "n_incomplete", "auth_res", "ligands"]].copy()
    D["complete"] = D.pop("status") == "ok"
    ref = pd.read_csv(f"{ROOT}/01_targets/reference_set.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("accession")
    D["is_reference"] = [ref.pdb[t] == p and ref.chain[t] == c for t, p, c in zip(D.target, D.pdb, D.auth_chain)]
    D["o1"], D["o2"] = ~D.is_reference, D.label_chain.str.len()
    D["o0"] = ~D.complete
    D = D.sort_values(["target", "pdb", "o1", "o0", "o2", "label_chain"]).drop(columns=["o0"]).drop(columns=["o1", "o2"]).reset_index(drop=True)
    ca = np.load(f"{OUT}/3_pocket_ca.npz")
    D["kept"], D["same_as"] = True, ""
    for c in CUTS:
        D[f"cluster_{c}"], D[f"rep_{c}"] = 0, False
    trees = {}
    for target, g in D.groupby("target", sort=True):
        idx = g.index.to_numpy()
        m = distances([ca[f"{target}|{p}|{c}"] for p, c in zip(g.pdb, g.label_chain)])
        pos = {i: k for k, i in enumerate(idx)}
        for _, e in g.groupby("pdb", sort=True):          # chains of one entry
            kept = []
            for i in e.index:
                near = [(m[pos[i], pos[j]], j) for j in kept]
                if near and min(near)[0] < SAME_CONFORMATION:
                    D.loc[i, ["kept", "same_as"]] = [False, D.label_chain[min(near)[1]]]
                else:
                    kept.append(i)
        k = np.array([i for i in idx if D.kept[i]])
        mk = m[np.ix_([pos[i] for i in k], [pos[i] for i in k])]
        Z = np.zeros((0, 4)) if len(k) == 1 else hier.linkage(squareform(mk, checks=False), "average")
        trees[f"{target}|linkage"] = Z
        trees[f"{target}|leaves"] = np.array([f"{D.pdb[i]}|{D.label_chain[i]}" for i in k])
        trees[f"{target}|distances"] = squareform(mk, checks=False).astype(np.float32)
        for c in CUTS:
            lab = np.ones(len(k), int) if len(k) == 1 else hier.fcluster(Z, c, "distance")
            order = {v: n + 1 for n, v in enumerate(pd.Series(lab).value_counts(sort=False).sort_index().sort_values(ascending=False, kind="stable").index)}
            lab = np.array([order[v] for v in lab])
            D.loc[k, f"cluster_{c}"] = lab
            for v in np.unique(lab):
                w = np.where(lab == v)[0]
                refs = [x for x in w if D.is_reference[k[x]]]
                full = np.array([x for x in w if D.complete[k[x]]])
                cand = full if len(full) else w                    # a complete pocket represents the cluster when there is one
                D.loc[k[refs[0] if refs else cand[np.argmin(mk[np.ix_(cand, w)].mean(1))]], f"rep_{c}"] = True
    D.to_csv(f"{OUT}/4_conformations.tsv", sep="\t", index=False)
    np.savez_compressed(f"{OUT}/4_dendrograms.npz", **trees)
    K = D[D.kept]
    print(f"  kept chains: {int(K.complete.sum())} complete, {int((~K.complete).sum())} partial; clusters whose representative is partial: " + ", ".join(f"{c} A: {int((~K[K[f'rep_{c}']].complete).sum())}" for c in CUTS))
    print(f"4_conformations.tsv: {len(D)} chains; kept {len(K)} in {K.pdb.nunique()} entries ({len(D) - len(K)} repeat the conformation of another chain of their entry)")
    print(f"  entries with more than one kept chain: {int((K.groupby(['target', 'pdb']).size() > 1).sum())}")
    for c in CUTS:
        n = K.groupby("target")[f"cluster_{c}"].max()
        print(f"  cut {c} A: {int(n.sum())} clusters; per target min {n.min()}, median {n.median():.0f}, max {n.max()}; targets with one cluster: {int((n == 1).sum())}; single-member clusters: {int((K.groupby(['target', f'cluster_{c}']).size() == 1).sum())}")


if __name__ == "__main__":
    main()
