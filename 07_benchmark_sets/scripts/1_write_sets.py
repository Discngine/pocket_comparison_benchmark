"""Benchmark sets, step 1: writes the five sets. Combines the final tables of stages 2 to 6; measures and chooses
nothing new.

Input : 02_same_protein_pockets/same_protein_pockets.tsv, 03_target_pairs/target_pairs.tsv,
        04_homolog_pockets/homolog_pockets.tsv, 05_same_ligand_pockets (same_ligand_sites.tsv,
        same_ligand_pockets.tsv, same_ligand_site_pockets.tsv, same_ligand_active_sites.tsv, same_ligand_decoy_targets.tsv),
        06_tough_m1/tough_m1_pairs.tsv.gz
Output (07_benchmark_sets/):
  pockets.tsv        every pocket of the benchmark once:
                       pocket         id = <pdb>_<label_chain> (mmCIF label_asym_id)
                       target         UniProt accession
                       pdb, label_chain, auth_chain
                       residues       pocket residues, author numbering, comma separated ('-' = residue not modelled)
                       complete       True: every pocket residue modelled with all heavy atoms
                       cluster        conformational cluster within the target (1 = largest);  representative: True/False
  queries.tsv        one row per query = the representative pocket of each conformational cluster:
                       query (pocket id), target, cluster, cluster_size, complete,
                       set1_actives, set2_actives, set3_actives, set3_from_homologs (part of set3_actives), decoys
                                      numbers of pockets (0 actives: not a query of that set)
  set1.tsv.gz, set2.tsv.gz
                     one row per comparison: query, pocket, label ('active' or 'decoy')
  set3.tsv.gz        the same, with a column source for the actives: 'similar target' (a pocket of another target) or
                     'homolog' (a pocket of 04_homolog_pockets/homolog_pockets.tsv, where its residues are listed
                     under (target of the query, pocket); all other pockets are in pockets.tsv)
  set 4 (same ligand, unrelated protein) is written per site, because all pockets of a site have the same actives
  and the same decoys (written pair by pair it would have several hundred million rows):
    set4_queries.tsv     query (pocket), site, representative (True: the pocket that defines the site), on_target
                         (True: the protein of the site is one of the targets)
    set4_actives.tsv.gz  site, pocket, kind: the actives of every query of that site; kind = 'ligand bound' (the
                         ligand is in the pocket) or 'same site' (the site in another structure of the protein)
    set4_decoys.tsv.gz   site, pocket: the decoys of every query of that site
                         Pocket ids: <pdb>_<protein chain>_<ligand chain> (ligand bound; residues in
                         05_same_ligand_pockets/same_ligand_pockets.tsv) or <pdb>_<chain>@<site> (same site;
                         residues in 05_same_ligand_pockets/same_ligand_site_pockets.tsv)
  set5.tsv.gz        TOUGH-M1 as published: query, pocket, label (pockets in 06_tough_m1/tough_m1_pockets.tsv)

Sets 1 to 3 (queries: the representatives of the conformational clusters).
Actives of a query pocket:
  set 1   the other pockets of its conformational cluster
  set 2   the pockets of the same target in its other conformational clusters
  set 3   all pockets of the targets labelled 'similar' to its target (same ECOD group, same site) and all homolog
          pockets of its target (homologous proteins outside the target list, 04_homolog_pockets)
Decoys of a query pocket, the same in the three sets: all pockets of the targets labelled 'decoy' for its target.
A query with no active in a set is not part of that set. Pockets of 'excluded' targets are never compared with it.

Set 4 (05_same_ligand_pockets). A site is one location of a drug-like ligand on one protein.
  queries  the ligand-bound pockets of a site (the pockets that hold the ligand)
  actives  every pocket of the active sites of the query's site (same ligand, unrelated protein): their ligand-bound
           pockets and the same sites in the other structures of those proteins, whatever is bound there
  decoys   the decoy pockets of the decoy targets of the query's site
Set 5: the pairs of 06_tough_m1/tough_m1_pairs.tsv.gz, unchanged.
"""
import json
import os
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
from common import read_tsv  # noqa: E402

HERE = f"{ROOT}/07_benchmark_sets"


def main():
    S = read_tsv(f"{ROOT}/02_same_protein_pockets/same_protein_pockets.tsv", text=("label_chain", "auth_chain", "ligands", "auth_res"))
    T = pd.read_csv(f"{ROOT}/03_target_pairs/target_pairs.tsv", sep="\t", usecols=["target", "other", "label"])
    S["pocket"] = S.pdb + "_" + S.label_chain
    assert not S.pocket.duplicated().any(), "a chain is the pocket of two targets"
    S["residues"] = [",".join("-" if x is None else x for x in json.loads(r)) for r in S.auth_res]
    P = S[["pocket", "target", "pdb", "label_chain", "auth_chain", "residues", "complete", "cluster", "representative"]].sort_values(["target", "cluster", "pocket"])
    P.to_csv(f"{HERE}/pockets.tsv", sep="\t", index=False)

    H = pd.read_csv(f"{ROOT}/04_homolog_pockets/homolog_pockets.tsv", sep="\t", usecols=["target", "pocket"], keep_default_na=False)
    assert not set(H.pocket) & set(P.pocket), "a homolog chain is also a pocket of a target"
    homologs = {t: sorted(g.pocket) for t, g in H.groupby("target")}
    by_target = {t: sorted(g.pocket) for t, g in P.groupby("target")}
    rel = {lab: g.groupby("target").other.apply(sorted).to_dict() for lab, g in T.groupby("label")}
    pockets_of = lambda targets: [p for t in targets for p in by_target[t]]  # noqa: E731
    sets, rows = {1: [], 2: [], 3: []}, []
    for q in P[P.representative].itertuples():
        own = P[P.target == q.target]
        act = {1: sorted(own[(own.cluster == q.cluster) & (own.pocket != q.pocket)].pocket), 2: sorted(own[own.cluster != q.cluster].pocket),
               }
        sim = pockets_of(rel["similar"].get(q.target, []))
        dec = pockets_of(rel["decoy"].get(q.target, []))
        hom = homologs.get(q.target, [])
        act[3] = sim + hom
        if act[3] and dec:
            sets[3] += [(q.pocket, p, "active", "similar target") for p in sim] + [(q.pocket, p, "active", "homolog") for p in hom] + [(q.pocket, p, "decoy", "") for p in dec]
        for n in (1, 2):
            if act[n] and dec:                               # a query without decoys (no decoy target) is in no set
                sets[n] += [(q.pocket, p, "active") for p in act[n]] + [(q.pocket, p, "decoy") for p in dec]
        rows.append(dict(query=q.pocket, target=q.target, cluster=q.cluster, cluster_size=int((own.cluster == q.cluster).sum()), complete=q.complete,
                         set1_actives=len(act[1]) * bool(dec), set2_actives=len(act[2]) * bool(dec), set3_actives=len(act[3]) * bool(dec),
                         set3_from_homologs=len(hom) * bool(dec), decoys=len(dec)))       # no decoys: the query is in no set, counts 0
    Q = pd.DataFrame(rows)
    Q.to_csv(f"{HERE}/queries.tsv", sep="\t", index=False)
    print(f"pockets.tsv: {len(P)} pockets of {P.target.nunique()} targets;  queries.tsv: {len(Q)} cluster representatives ({int(Q.complete.sum())} complete pockets)")
    print(f"  decoys per query: min {Q.decoys.min()}, median {int(Q.decoys.median())}, max {Q.decoys.max()}")
    for n, r in sets.items():
        D = pd.DataFrame(r, columns=["query", "pocket", "label"] + ["source"] * (n == 3))
        D.to_csv(f"{HERE}/set{n}.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
        a = Q[f"set{n}_actives"]
        a = a[a > 0]
        print(f"set{n}.tsv.gz: {len(a)} queries of {Q[Q[f'set{n}_actives'] > 0].target.nunique()} targets; {len(D)} comparisons = {int((D.label == 'active').sum())} active + {int((D.label == 'decoy').sum())} decoy; "
              f"actives per query: min {a.min()}, median {int(a.median())}, max {a.max()}" + (f"; actives from homologs: {int((D.source == 'homolog').sum())}" if n == 3 else ""))

    # set 4: same ligand, unrelated protein (written per site)
    L = f"{ROOT}/05_same_ligand_pockets"
    S4 = pd.read_csv(f"{L}/same_ligand_sites.tsv", sep="\t", keep_default_na=False)
    LP = pd.read_csv(f"{L}/same_ligand_pockets.tsv", sep="\t", keep_default_na=False, usecols=["pocket", "site", "decoy_of"])
    SP = pd.read_csv(f"{L}/same_ligand_site_pockets.tsv", sep="\t", keep_default_na=False, usecols=["pocket", "site"])
    members = pd.concat([LP[LP.site != ""][["pocket", "site"]].assign(kind="ligand bound"), SP.assign(kind="same site")], ignore_index=True)
    members["representative"] = members.pocket == members.site
    members["on_target"] = members.site.map(S4.set_index("site").target) != ""
    Q4 = members[members.kind == "ligand bound"].rename(columns={"pocket": "query"})[["query", "site", "representative", "on_target"]].sort_values(["site", "query"])
    assert not Q4["query"].duplicated().any()
    Q4.to_csv(f"{HERE}/set4_queries.tsv", sep="\t", index=False)
    AS = pd.read_csv(f"{L}/same_ligand_active_sites.tsv", sep="\t", keep_default_na=False)
    A4 = AS[["site", "active_site"]].merge(members[["pocket", "site", "kind"]].rename(columns={"site": "active_site"}), on="active_site")[["site", "pocket", "kind"]].sort_values(["site", "kind", "pocket"])
    A4.to_csv(f"{HERE}/set4_actives.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
    DT = pd.read_csv(f"{L}/same_ligand_decoy_targets.tsv", sep="\t", keep_default_na=False)
    D4 = DT.merge(LP[LP.decoy_of != ""][["pocket", "decoy_of"]].rename(columns={"decoy_of": "decoy_target"}), on="decoy_target")[["site", "pocket"]].sort_values(["site", "pocket"])
    D4.to_csv(f"{HERE}/set4_decoys.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
    assert not set(zip(A4.site, A4.pocket)) & set(zip(D4.site, D4.pocket))
    # sets 1-3 and set 4 must not contradict each other: two targets that hold the same ligand in their benchmark pockets
    # (active sites of each other in set 4) are not decoys of each other in sets 1-3
    in_pocket = LP[LP.decoy_of != ""].groupby("site").decoy_of.first().to_dict()           # site -> target whose pocket it lies in
    clash = sorted({(in_pocket[a], in_pocket[b]) for a, b in zip(AS.site, AS.active_site) if a in in_pocket and b in in_pocket and in_pocket[b] in rel["decoy"].get(in_pocket[a], [])})
    assert not clash, f"active in set 4 and decoy in sets 1-3: {clash[:5]}"
    nq, na, nd = Q4.groupby("site").size(), A4.groupby("site").size(), D4.groupby("site").size().reindex(S4.site, fill_value=0)
    ab = A4[A4.kind == "ligand bound"].groupby("site").size().reindex(S4.site, fill_value=0)
    tq = Q4[Q4.on_target].groupby("site").size()
    print(f"set 4: {len(S4)} sites; {len(Q4)} queries ({int(Q4.representative.sum())} representatives; {int(Q4.on_target.sum())} on targets)")
    print(f"  per query: actives median {int(na.reindex(Q4.site).median())} (ligand bound: median {int(ab.reindex(Q4.site).median())}), decoys median {int(nd.reindex(Q4.site).median())}")
    print(f"  comparisons: {int((nq * na.reindex(nq.index)).sum())} active ({int((nq * ab.reindex(nq.index)).sum())} ligand bound) + {int((nq * nd.reindex(nq.index)).sum())} decoy;  "
          f"representatives only: {int(na.sum())} active + {int(nd.sum())} decoy;  queries on targets only: {int((tq * na.reindex(tq.index)).sum())} active + {int((tq * nd.reindex(tq.index)).sum())} decoy")
    # set 5: TOUGH-M1, unchanged
    T5 = pd.read_csv(f"{ROOT}/06_tough_m1/tough_m1_pairs.tsv.gz", sep="\t", usecols=["query", "pocket", "label"])
    T5.to_csv(f"{HERE}/set5.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
    print(f"set5.tsv.gz: {T5['query'].nunique()} queries; {len(T5)} comparisons = {int((T5.label == 'active').sum())} active + {int((T5.label == 'decoy').sum())} decoy")


if __name__ == "__main__":
    main()
