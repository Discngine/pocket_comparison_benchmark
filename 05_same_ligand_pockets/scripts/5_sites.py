"""Same-ligand pockets, step 5: ligand sites, which sites hold the same ligand in unrelated proteins, and the decoy
targets of each site. Applies the rules below; chooses nothing else. No structure is read.

Input : 05_same_ligand_pockets/intermediate/1_components.tsv, 3_ligand_pockets.tsv, 4_pocket_proteins.tsv
        03_target_pairs/target_pairs.tsv, intermediate/3_ecod_domains.tsv; UniProt sequences of the targets
Output: 05_same_ligand_pockets/same_ligand_sites.tsv          site (= the ligand pocket that defines it), protein, comp,
                                                              target (accession if the protein is one of the targets),
                                                              ecod_X, n_ligand_bound, n_active_sites, n_decoy_targets
        05_same_ligand_pockets/same_ligand_pockets.tsv        every ligand pocket used: pocket, site (if it belongs to a
                                                              site of the set), decoy_of (accession if it is a decoy
                                                              pocket of that target), pdb, comp, ligand_chain,
                                                              label_chain, auth_chain, residues, n_residues, complete
        05_same_ligand_pockets/same_ligand_active_sites.tsv   site, active_site, tanimoto (both directions)
        05_same_ligand_pockets/same_ligand_decoy_targets.tsv  site, decoy_target
        05_same_ligand_pockets/intermediate/5_all_sites.tsv, 5_site_pairs.tsv   all sites; all same-ligand pairs with status

Rules
  same ligand   two components are the same ligand if they are identical or have Tanimoto >= TANIMOTO (Morgan, radius 3,
                2048 bits, as in step 2).
  protein       the UniProt accession of the chain's entity if it has exactly one, else the entity itself.
  site          the ligand pockets of one protein are taken in the order complete first, then PDB code, protein chain,
                ligand chain. A pocket joins the first site of its protein that holds the same ligand and contains at
                least MIN_OVERLAP of its residues (entities of one protein are aligned to compare positions);
                otherwise it starts a new site and defines it.
  active sites  two sites of the same ligand on different proteins are each other's actives if the proteins are
                unrelated: both pocket domains classified in ECOD with no shared X group (second domains included),
                and Smith-Waterman E-value of the two chain sequences > 0.001 (statistic of 03_target_pairs step 4).
                Only sites with at least one active site are in the set.
  decoy targets of a site on protein P: the targets D (other than P) that
                - are unrelated to P: no ECOD X group shared by the site's domain and D's pocket domain, and label 'decoy'
                  in target_pairs.tsv if P is a target, else E-value of the site's chain against D's sequence > 0.001;
                - are unrelated in the same way to the protein of every active site of the site (so that a relative
                  of an active is not a decoy);
                - hold no component that is the same ligand in their own pocket.
  decoy pockets of a target: its ligand pockets with at least MIN_IN_TARGET_POCKET of the residues inside its pocket.
Usage: 5_sites.py [processes]
"""
import importlib
import json
import math
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd
import parasail
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
sys.path.insert(0, f"{ROOT}/03_target_pairs/scripts")
from common import align_map, entity_info_cached, read_tsv, uniprot_sequence  # noqa: E402

RDLogger.DisableLog("rdApp.*")
seqsim = importlib.import_module("4_sequence_similarity")      # EVALUE, LAMBDA, K, DB_RESIDUES
TANIMOTO = 0.9
MIN_OVERLAP = 0.5
MIN_IN_TARGET_POCKET = 0.5
HERE = f"{ROOT}/05_same_ligand_pockets"
OUT = f"{HERE}/intermediate"


def evalue(job):
    a, b = job
    score = parasail.sw_striped_sat(a, b, 11, 1, parasail.blosum62).score
    bits = (seqsim.LAMBDA * score - math.log(seqsim.K)) / math.log(2)
    return min(len(a), len(b)) * seqsim.DB_RESIDUES * 2 ** -bits


def main():
    n_proc = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    P = read_tsv(f"{OUT}/3_ligand_pockets.tsv", text=("comp", "ligand_chain", "ligand_auth", "label_chain", "auth_chain", "residues", "label_seq", "pocket_seq"))
    P = P[P.status == "ok"].merge(read_tsv(f"{OUT}/4_pocket_proteins.tsv", text=("proteins", "ecod_X", "ecod_second_X", "target")), on=["pocket", "entity"])
    info = entity_info_cached("rcsb/same_ligand_entity_info", sorted(P.entity.unique()))
    seq = {e: ((info.get(e) or {}).get("entity_poly") or {}).get("pdbx_seq_one_letter_code_can", "").replace("\n", "") for e in P.entity.unique()}
    P["protein"] = [p if p and "," not in p else f"entity {e}" for p, e in zip(P.proteins, P.entity)]
    P["o"] = ~P.complete.astype(bool)
    P = P.sort_values(["protein", "o", "pdb", "label_chain", "ligand_chain"]).reset_index(drop=True)

    # same ligand: identical or Tanimoto >= TANIMOTO
    C = pd.read_csv(f"{OUT}/1_components.tsv", sep="\t", keep_default_na=False).set_index("comp").smiles
    comps = sorted(P.comp.unique())
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=3, fpSize=2048)
    fps = [gen.GetFingerprint(Chem.MolFromSmiles(C[c])) for c in comps]
    same = {}
    for i, c in enumerate(comps):
        sim = np.array(DataStructs.BulkTanimotoSimilarity(fps[i], fps))
        same[c] = {comps[j]: (1.0 if j == i else round(float(sim[j]), 3)) for j in np.where(sim >= TANIMOTO)[0]}

    # sites
    amaps = {}

    def inside(m, r):
        pm, pr = json.loads(m.label_seq), set(json.loads(r.label_seq))
        if seq[m.entity] != seq[r.entity]:
            k = (seq[m.entity], seq[r.entity])
            if k not in amaps:
                amaps[k] = {q: s[0] for q, s in align_map(*k)[0].items()}
            pm = [amaps[k].get(p) for p in pm]
        return sum(p in pr for p in pm) / len(pm)

    site_of = {}
    for _, g in P.groupby("protein", sort=False):
        reps = []
        for m in g.itertuples():
            for r in reps:
                if m.comp in same[r.comp] and inside(m, r) >= MIN_OVERLAP:
                    site_of[m.pocket] = r.pocket
                    break
            else:
                reps.append(m)
                site_of[m.pocket] = m.pocket
    P["site"] = P.pocket.map(site_of)
    S = P[P.pocket == P.site].set_index("pocket")
    print(f"ligand pockets: {len(P)} on {P.protein.nunique()} proteins; sites: {len(S)}", flush=True)

    # pairs of sites with the same ligand on different proteins
    by_comp = S.reset_index().groupby("comp").pocket.apply(list).to_dict()
    X = lambda r: {r.ecod_X, r.ecod_second_X} - {""}  # noqa: E731
    pairs = []
    for c, sites in by_comp.items():
        for c2, t in same[c].items():
            if c2 < c or c2 not in by_comp:
                continue
            for a in sites:
                for b in by_comp[c2]:
                    if (c2 == c and b <= a) or S.protein[a] == S.protein[b]:
                        continue
                    xa, xb = X(S.loc[a]), X(S.loc[b])
                    pairs.append(dict(site_a=a, site_b=b, tanimoto=t, status="not in ECOD" if not xa or not xb else "same ECOD group" if xa & xb else ""))
    Q = pd.DataFrame(pairs)
    todo = Q[Q.status == ""]
    keys = sorted({tuple(sorted((seq[S.entity[a]], seq[S.entity[b]]))) for a, b in zip(todo.site_a, todo.site_b)})
    with Pool(n_proc) as pool:
        ev = dict(zip(keys, pool.map(evalue, keys, chunksize=50)))
    Q["evalue"] = [ev.get(tuple(sorted((seq[S.entity[a]], seq[S.entity[b]])))) if s == "" else None for a, b, s in zip(Q.site_a, Q.site_b, Q.status)]
    Q.loc[(Q.status == "") & (Q.evalue <= seqsim.EVALUE), "status"] = "sequence related"
    Q.loc[Q.status == "", "status"] = "unrelated"
    Q.sort_values(["site_a", "site_b"]).to_csv(f"{OUT}/5_site_pairs.tsv", sep="\t", index=False)
    U = Q[Q.status == "unrelated"]
    R = pd.concat([U.rename(columns={"site_a": "site", "site_b": "active_site"}), U.rename(columns={"site_b": "site", "site_a": "active_site"})])[["site", "active_site", "tanimoto"]]
    R = R.sort_values(["site", "active_site"])
    R.to_csv(f"{HERE}/same_ligand_active_sites.tsv", sep="\t", index=False)
    in_set = sorted(set(R.site))

    # decoy targets
    T = pd.read_csv(f"{ROOT}/03_target_pairs/target_pairs.tsv", sep="\t", usecols=["target", "other", "label"])
    decoy_label = {(a, b) for a, b, lab in zip(T.target, T.other, T.label) if lab == "decoy"}
    E3 = read_tsv(f"{ROOT}/03_target_pairs/intermediate/3_ecod_domains.tsv", text=("ecod_X", "second_X")).set_index("accession")
    targets = sorted(E3.index)
    tx = {d: {E3.ecod_X[d], E3.second_X[d]} - {""} for d in targets}
    TP = P[(P.target != "") & (P.in_target_pocket >= MIN_IN_TARGET_POCKET)]
    held = TP.groupby("target").comp.apply(set).to_dict()
    actives_of = R.groupby("site").active_site.apply(list).to_dict()
    need = sorted({(seq[S.entity[s]], d) for s in in_set if S.protein[s] not in tx for d in targets if not (X(S.loc[s]) & tx[d])})
    with Pool(n_proc) as pool:
        ev2 = dict(zip(need, pool.map(evalue, [(a, uniprot_sequence(d)) for a, d in need], chunksize=200)))
    xs = {s: X(S.loc[s]) for s in in_set}

    def unrelated(s, d):                                    # site s (on its protein) and target d
        if S.protein[s] == d or xs[s] & tx[d]:
            return False
        return (S.protein[s], d) in decoy_label if S.protein[s] in tx else ev2[(seq[S.entity[s]], d)] > seqsim.EVALUE

    rows = []
    for s in in_set:
        ligands = set(same[S.comp[s]])
        for d in targets:
            if not (held.get(d, set()) & ligands) and unrelated(s, d) and all(unrelated(a, d) for a in actives_of[s]):
                rows.append((s, d))
    DT = pd.DataFrame(rows, columns=["site", "decoy_target"])
    DT.to_csv(f"{HERE}/same_ligand_decoy_targets.tsv", sep="\t", index=False)

    # tables
    S = S.assign(n_ligand_bound=P.groupby("site").size(), n_active_sites=R.groupby("site").size(), n_decoy_targets=DT.groupby("site").size())
    S["target"] = [p if p in tx else "" for p in S.protein]
    cols = ["protein", "comp", "target", "ecod_X", "n_ligand_bound", "n_active_sites", "n_decoy_targets"]
    S[cols].rename_axis("site").to_csv(f"{OUT}/5_all_sites.tsv", sep="\t")
    SS = S.loc[in_set, cols].rename_axis("site")
    SS[["n_active_sites", "n_decoy_targets"]] = SS[["n_active_sites", "n_decoy_targets"]].fillna(0).astype(int)
    SS.to_csv(f"{HERE}/same_ligand_sites.tsv", sep="\t")
    P["site"] = [s if s in set(in_set) else "" for s in P.site]
    P["decoy_of"] = [t if p in set(TP.pocket) else "" for t, p in zip(P.target, P.pocket)]
    used = P[(P.site != "") | (P.decoy_of != "")]
    used[["pocket", "site", "decoy_of", "pdb", "comp", "ligand_chain", "label_chain", "auth_chain", "residues", "n_residues", "complete"]].sort_values("pocket").to_csv(
        f"{HERE}/same_ligand_pockets.tsv", sep="\t", index=False)

    print(f"5_site_pairs.tsv: {len(Q)} pairs of sites with the same ligand on different proteins; status {Q.status.value_counts().to_dict()}")
    print(f"same_ligand_sites.tsv: {len(SS)} sites on {SS.protein.nunique()} proteins ({int((SS.target != '').sum())} sites on {SS[SS.target != ''].target.nunique()} targets), {SS.comp.nunique()} ligands; "
          f"ligand-bound pockets {int(SS.n_ligand_bound.sum())}; active sites per site: median {int(SS.n_active_sites.median())}, max {SS.n_active_sites.max()}")
    print(f"same_ligand_decoy_targets.tsv: decoy targets per site: min {SS.n_decoy_targets.min()}, median {int(SS.n_decoy_targets.median())}, max {SS.n_decoy_targets.max()}; sites without decoy target: {int((SS.n_decoy_targets == 0).sum())}")
    print(f"same_ligand_pockets.tsv: {len(used)} pockets ({int((used.site != '').sum())} in a site of the set, {int((used.decoy_of != '').sum())} decoy pockets of targets)")
    print(f"  ligands with most sites: {SS.comp.value_counts().head(8).to_dict()}")


if __name__ == "__main__":
    main()
