"""TOUGH-M1, step 2: version record. Chooses nothing.

Output: 06_tough_m1/tough_m1.VERSION.txt, 06_tough_m1/structures.sha256.tsv
Usage: .pixi/envs/default/bin/python 06_tough_m1/scripts/2_version_record.py <version>
"""
import glob
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
import common  # noqa: E402
import pandas as pd  # noqa: E402

HERE = f"{ROOT}/06_tough_m1"
P = pd.read_csv(f"{HERE}/tough_m1_pockets.tsv", sep="\t")
with open(f"{HERE}/structures.sha256.tsv", "w") as f:
    f.write("pocket\tsha256\tbytes\n")
    for n in P.pocket:
        p = f"{ROOT}/structures_tough_m1/{n}.cif.gz"
        f.write(f"{n}\t{common.sha256_file(p)}\t{os.path.getsize(p)}\n")
lines = [("version", sys.argv[1]), ("written_utc", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())),
         ("source", "TOUGH-M1, Govindaraj & Brylinski, BMC Bioinformatics 19:91 (2018), doi:10.7910/DVN/L7H7JJ (CC0); pair lists from the authors' OSF project"),
         ("content", f"{len(P)} pockets, {sum(1 for _ in __import__('gzip').open(f'{HERE}/tough_m1_pairs.tsv.gz')) - 1} pairs")]
for f in ["TOUGH-M1_dataset.tar.gz", "TOUGH-M1_pocket.list", "TOUGH-M1_positive.list", "TOUGH-M1_negative.list"]:
    lines.append((f"cache/tough_m1/{f} sha256", common.sha256_file(f"{common.CACHE}/tough_m1/{f}")))
for p in ["tough_m1_pockets.tsv", "tough_m1_pairs.tsv.gz", "structures.sha256.tsv", "run.sh"] + sorted(os.path.relpath(x, HERE) for x in glob.glob(f"{HERE}/scripts/*.py") + glob.glob(f"{HERE}/intermediate/*.tsv")):
    lines.append((f"06_tough_m1/{p} sha256", common.sha256_file(f"{HERE}/{p}")))
with open(f"{HERE}/tough_m1.VERSION.txt", "w") as f:
    f.writelines(f"{k}: {v}\n" for k, v in lines)
print(open(f"{HERE}/tough_m1.VERSION.txt").read())
