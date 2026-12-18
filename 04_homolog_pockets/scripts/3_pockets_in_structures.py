"""Homolog pockets, step 3: the mapped pocket in the coordinates of every chain of the homolog entities.

Input : 04_homolog_pockets/intermediate/2_homolog_entities.tsv (rows with status ok); the entries are downloaded
        from RCSB into structures/
Output: 04_homolog_pockets/intermediate/3_pockets_in_structures.tsv, one row per (target, chain of the entity):
          target, pdb, entity, label_chain, auth_chain, status, n_not_modelled, n_incomplete, pocket_seq,
          n_pocket_diff, auth_res, ligands        as in 02_same_protein_pockets step 3
        04_homolog_pockets/intermediate/3_pocket_ca.npz   CA coordinates of the pocket residues of the used chains,
                                                         key '<target>|<pdb>|<label_chain>'

The rules and the code are those of 02_same_protein_pockets/scripts/3_pockets_in_structures.py (at least 80 % of the
pocket residues modelled, standard residues, complete backbone, at most half without full side chain). The only
difference: the pocket residues are compared with the mapped residues of the homolog (mapped_pocket of step 2), not
with the reference pocket of the target, so 'pocket differs' here means that the coordinates do not carry the
residues of the deposited sequence at the pocket positions.
Usage: 3_pockets_in_structures.py [processes]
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
from common import cif_path  # noqa: E402

same = importlib.import_module("3_pockets_in_structures")       # process(), USED: the rules of stage 2
OUT = f"{ROOT}/04_homolog_pockets/intermediate"


def main():
    H = pd.read_csv(f"{OUT}/2_homolog_entities.tsv", sep="\t", dtype={"chains": str}, keep_default_na=False)
    H = H[H.status == "ok"]
    jobs = {}
    for r in H.itertuples():
        jobs.setdefault(r.pdb, []).append((r.target, r.entity, json.loads(r.label_seq), r.mapped_pocket))
    jobs = sorted(jobs.items())
    need = [p for p, _ in jobs if cif_path(p, download=False) is None]
    print(f"{len(jobs)} entries; {len(need)} to download from RCSB", flush=True)
    with ThreadPool(8) as tp:
        got = tp.map(cif_path, need)
    print(f"{sum(g is None for g in got)} could not be downloaded", flush=True)
    rows = []
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 16) as pool:
        for i, res in enumerate(pool.imap_unordered(same.process, jobs, chunksize=4)):
            rows.extend(res)
            if i % 2000 == 0:
                print(i, len(jobs), flush=True)
    df = pd.DataFrame(rows).sort_values(["target", "pdb", "label_chain"], na_position="first").reset_index(drop=True)
    np.savez_compressed(f"{OUT}/3_pocket_ca.npz", **{f"{r.target}|{r.pdb}|{r.label_chain}": r.ca for r in df[df.status.isin(same.USED)].itertuples()})
    cols = ["target", "pdb", "entity", "label_chain", "auth_chain", "status", "n_not_modelled", "n_incomplete", "pocket_seq", "n_pocket_diff", "auth_res", "ligands"]
    df[cols].to_csv(f"{OUT}/3_pockets_in_structures.tsv", sep="\t", index=False)
    ok = df[df.status.isin(same.USED)]
    print(f"3_pockets_in_structures.tsv: {len(df)} (target, chain) rows in {df.pdb.nunique()} entries")
    print("  status:", df.status.str.slice(0, 30).value_counts().to_dict())
    print(f"  used (ok + ok, partial): {len(ok)} rows, {ok.pdb.nunique()} entries, for {ok.target.nunique()} targets")


if __name__ == "__main__":
    main()
