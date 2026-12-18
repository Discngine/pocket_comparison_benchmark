"""Homolog pockets, step 5: version record of homolog_pockets.tsv. Chooses nothing.

Output: 04_homolog_pockets/homolog_pockets.VERSION.txt, 04_homolog_pockets/structures.sha256.tsv (the structure files used)
Usage: .pixi/envs/default/bin/python 04_homolog_pockets/scripts/5_version_record.py <version>
"""
import glob
import importlib
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: E402
import pandas as pd  # noqa: E402

HERE = f"{ROOT}/04_homolog_pockets"
day = lambda p: time.strftime("%Y-%m-%d", time.gmtime(os.path.getmtime(p)))  # noqa: E731
s1 = importlib.import_module("1_sequence_search")
H = pd.read_csv(f"{HERE}/homolog_pockets.tsv", sep="\t", keep_default_na=False)
with open(f"{HERE}/structures.sha256.tsv", "w") as f:
    f.write("pdb\tsha256\tbytes\n")
    for pdb in sorted(H.pdb.unique()):
        p = f"{common.STRUCTURES}/{pdb.lower()}.cif.gz"
        f.write(f"{pdb}\t{common.sha256_file(p)}\t{os.path.getsize(p)}\n")
import subprocess  # noqa: E402
mm = subprocess.run(["mmseqs", "version"], capture_output=True, text=True).stdout.strip()
lines = [("version", sys.argv[1]), ("written_utc", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())),
         ("homolog_pockets.tsv", f"{len(H)} pockets, {H.pdb.nunique()} entries, {H.protein.nunique()} proteins, {H.target.nunique()} targets"),
         ("sequence search", f"MMseqs2 {mm}, local, E-value <= {s1.EVALUE:g}, sensitivity {s1.SENSITIVITY}, no limit on hits"),
         ("pdb_seqres.txt.gz", f"{s1.SEQRES_URL}, file of {day(s1.SEQRES)}, sha256 {common.sha256_file(s1.SEQRES)}"),
         ("pocket mapping", "Smith-Waterman BLOSUM62 11/1, target UniProt segment against the entity sequence; every pocket position aligned"),
         ("structure rules", "those of 02_same_protein_pockets steps 3 and 4 (imported code)")]
for name in ["01_targets/reference_set", "02_same_protein_pockets/same_protein_pockets", "03_target_pairs/target_pairs"]:
    v = [ln.split(": ", 1)[1].strip() for ln in open(f"{ROOT}/{name}.VERSION.txt") if ln.startswith("version:")][0]
    lines.append((f"made from {name}.tsv", f"version {v}, sha256 {common.sha256_file(f'{ROOT}/{name}.tsv')}"))
for p in ["homolog_pockets.tsv", "structures.sha256.tsv", "run.sh"] + sorted(os.path.relpath(x, HERE) for x in glob.glob(f"{HERE}/scripts/*.py") + glob.glob(f"{HERE}/intermediate/*.tsv") + glob.glob(f"{HERE}/intermediate/*.npz")):
    lines.append((f"04_homolog_pockets/{p} sha256", common.sha256_file(f"{HERE}/{p}")))
for p in ["02_same_protein_pockets/scripts/3_pockets_in_structures.py", "02_same_protein_pockets/scripts/4_conformations.py", "shared_code/common.py"]:
    lines.append((f"{p} sha256", common.sha256_file(f"{ROOT}/{p}")))
with open(f"{HERE}/homolog_pockets.VERSION.txt", "w") as f:
    f.writelines(f"{k}: {v}\n" for k, v in lines)
print(open(f"{HERE}/homolog_pockets.VERSION.txt").read())
