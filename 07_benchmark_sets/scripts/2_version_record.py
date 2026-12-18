"""Benchmark sets, step 2: version record of the sets. Chooses nothing.

Output: 07_benchmark_sets/benchmark_sets.VERSION.txt
Usage: .pixi/envs/default/bin/python 07_benchmark_sets/scripts/2_version_record.py <version>
"""
import glob
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
import common  # noqa: E402
import pandas as pd  # noqa: E402

HERE = f"{ROOT}/07_benchmark_sets"
Q = pd.read_csv(f"{HERE}/queries.tsv", sep="\t")
lines = [("version", sys.argv[1]), ("written_utc", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())),
         ("content", f"{sum(1 for _ in open(f'{HERE}/pockets.tsv')) - 1} pockets, {Q.target.nunique()} targets, {len(Q)} queries; queries per set: "
                     + ", ".join(f"set {n}: {int((Q[f'set{n}_actives'] > 0).sum())}" for n in (1, 2, 3))
                     + f", set 4: {sum(1 for _ in open(f'{HERE}/set4_queries.tsv')) - 1}, set 5: " + str(pd.read_csv(f"{HERE}/set5.tsv.gz", sep="\t", usecols=["query"])["query"].nunique()))]
for name, p in [("01_targets/reference_set.tsv", None), ("02_same_protein_pockets/same_protein_pockets.tsv", None), ("03_target_pairs/target_pairs.tsv", None), ("04_homolog_pockets/homolog_pockets.tsv", None),
                ("05_same_ligand_pockets/same_ligand_sites.tsv", "05_same_ligand_pockets/same_ligand_pockets"), ("06_tough_m1/tough_m1_pairs.tsv.gz", "06_tough_m1/tough_m1")]:
    v = [ln.split(": ", 1)[1].strip() for ln in open(f"{ROOT}/{p or name.rsplit('.', 1)[0]}.VERSION.txt") if ln.startswith("version:")][0]
    lines.append((f"made from {name}", f"version {v}, sha256 {common.sha256_file(f'{ROOT}/{name}')}"))
for p in ["pockets.tsv", "queries.tsv", "set1.tsv.gz", "set2.tsv.gz", "set3.tsv.gz", "set4_queries.tsv", "set4_actives.tsv.gz", "set4_decoys.tsv.gz", "set5.tsv.gz", "run.sh"] + sorted(os.path.relpath(x, HERE) for x in glob.glob(f"{HERE}/scripts/*.py")):
    lines.append((f"07_benchmark_sets/{p} sha256", common.sha256_file(f"{HERE}/{p}")))
with open(f"{HERE}/benchmark_sets.VERSION.txt", "w") as f:
    f.writelines(f"{k}: {v}\n" for k, v in lines)
print(open(f"{HERE}/benchmark_sets.VERSION.txt").read())
