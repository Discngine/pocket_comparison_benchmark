"""Same-ligand pockets, step 7: the sites of step 6 in the coordinates of the other structures of their protein.

Input : 05_same_ligand_pockets/intermediate/6_site_structures.tsv (status ok), 3_ligand_pockets.tsv; the entries are
        downloaded from RCSB into structures/
Output: 05_same_ligand_pockets/intermediate/7_site_chains.tsv      every chain examined, with its status
        05_same_ligand_pockets/same_ligand_site_pockets.tsv        one row per pocket = a site seen in another chain:
            pocket       <pdb>_<label chain>@<site>
            site         the site (same_ligand_sites.tsv)
            protein      UniProt accession
            pdb, label_chain, auth_chain
            residues     the residues of the site in this chain, author numbering, in the order of the site
                         ('-' = not modelled)
            complete     True: every residue modelled with all heavy atoms

Rules and code of 02_same_protein_pockets: step 3 (at least 80 % of the residues modelled, standard residues identical
to those of the site, complete backbone, at most half without full side chain) and step 4 (chains of one entry, per
site: complete pockets first, then chain name; a chain is kept if it differs by >= 0.5 A from the chains already
kept). A chain that carries a ligand-bound pocket of the same site is not repeated.
Usage: 7_site_pockets.py [processes]
"""
import importlib
import json
import os
import sys
from multiprocessing import Pool
from multiprocessing.pool import ThreadPool

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
sys.path.insert(0, f"{ROOT}/02_same_protein_pockets/scripts")
from common import cif_path, read_tsv  # noqa: E402

same = importlib.import_module("3_pockets_in_structures")
conf = importlib.import_module("4_conformations")
HERE = f"{ROOT}/05_same_ligand_pockets"
OUT = f"{HERE}/intermediate"


def main():
    H = pd.read_csv(f"{OUT}/6_site_structures.tsv", sep="\t", keep_default_na=False)
    H = H[H.status == "ok"]
    jobs = {}
    for r in H.itertuples():
        jobs.setdefault(r.pdb, []).append((r.site, r.entity, json.loads(r.label_seq), r.mapped_pocket))
    jobs = sorted(jobs.items())
    need = [p for p, _ in jobs if cif_path(p, download=False) is None]
    print(f"{len(jobs)} entries; {len(need)} to download from RCSB", flush=True)
    with ThreadPool(8) as tp:
        got = tp.map(cif_path, need)
    print(f"{sum(g is None for g in got)} could not be downloaded", flush=True)
    rows = []
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 8) as pool:
        for res in pool.imap_unordered(same.process, jobs, chunksize=4):
            rows.extend(res)
    D = pd.DataFrame(rows).rename(columns={"target": "site"})
    M = pd.read_csv(f"{HERE}/same_ligand_pockets.tsv", sep="\t", keep_default_na=False)
    bound = set(zip(M.site, M.pdb, M.label_chain))
    D.loc[[(s, p, c) in bound for s, p, c in zip(D.site, D.pdb, D.label_chain)], "status"] = "ligand-bound pocket of the site"
    D["used"] = D.status.isin(same.USED)
    D["complete"] = D.status == "ok"
    D["o1"], D["o2"] = ~D.complete, D.label_chain.astype(str).str.len()
    D = D.sort_values(["site", "pdb", "o1", "o2", "label_chain"], na_position="first").reset_index(drop=True)
    keep = D.used.to_numpy().copy()
    for _, g in D[D.used].groupby(["site", "pdb"], sort=False):
        if len(g) == 1:
            continue
        m = conf.distances([r.ca for r in g.itertuples()])
        kept = []
        for k, i in enumerate(g.index):
            if kept and min(m[k, j] for j in kept) < conf.SAME_CONFORMATION:
                keep[i] = False
            else:
                kept.append(k)
    D.loc[D.used & ~keep, "status"] = "repeats a chain of its entry"
    cols = ["site", "pdb", "entity", "label_chain", "auth_chain", "status", "n_not_modelled", "n_incomplete"]
    D[cols].to_csv(f"{OUT}/7_site_chains.tsv", sep="\t", index=False)
    F = D[keep].copy()
    prot = H.drop_duplicates("site").set_index("site").protein
    F["protein"] = F.site.map(prot)
    F["pocket"] = F.pdb + "_" + F.label_chain + "@" + F.site
    F["residues"] = [",".join("-" if x is None else x for x in json.loads(r)) for r in F.auth_res]
    F = F[["pocket", "site", "protein", "pdb", "label_chain", "auth_chain", "residues", "complete"]].sort_values(["site", "pocket"])
    assert not F.pocket.duplicated().any()
    F.to_csv(f"{HERE}/same_ligand_site_pockets.tsv", sep="\t", index=False)
    n = F.groupby("site").size()
    print(f"7_site_chains.tsv: {len(D)} (site, chain) rows in {D.pdb.nunique()} entries; status {D.status.str.slice(0, 30).value_counts().to_dict()}")
    print(f"same_ligand_site_pockets.tsv: {len(F)} pockets for {F.site.nunique()} sites on {F.protein.nunique()} proteins, in {F.pdb.nunique()} entries; {int(F.complete.sum())} complete; "
          f"pockets per site: median {int(n.median())}, max {n.max()}")


if __name__ == "__main__":
    main()
