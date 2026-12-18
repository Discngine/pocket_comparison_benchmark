"""Target pairs, step 7: version record of target_pairs.tsv: what it is and what it was made from. Chooses nothing.

Output: 03_target_pairs/target_pairs.VERSION.txt
Usage: .pixi/envs/default/bin/python 03_target_pairs/scripts/8_version_record.py <version>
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

HERE = f"{ROOT}/03_target_pairs"
day = lambda p: time.strftime("%Y-%m-%d", time.gmtime(os.path.getmtime(p)))  # noqa: E731
s1, s2, s4, s5, s6 = (importlib.import_module(m) for m in ("1_chembl_actives", "2_shared_ligands", "4_sequence_similarity", "5_site_correspondence", "6_shared_pdb_ligands"))
T = pd.read_csv(f"{HERE}/target_pairs.tsv", sep="\t")
chembl = common.cached("chembl/actives/status", lambda: common.get_retry(f"{s1.API}/status.json").json())     # asked once, then kept
acts = glob.glob(f"{common.CACHE}/chembl/actives/activities/*.json.gz")
ecod = f"{ROOT}/cache/ecod/ecod.latest.domains.txt"
lines = [("version", sys.argv[1]), ("written_utc", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())),
         ("target_pairs.tsv sha256", common.sha256_file(f"{HERE}/target_pairs.tsv")),
         ("target_pairs.tsv content", f"{len(T)} ordered pairs of {T.target.nunique()} targets; unordered: " + ", ".join(f"{k} {v // 2}" for k, v in T.label.value_counts().items())),
         ("starts from 01_targets/reference_set.tsv sha256", common.sha256_file(f"{ROOT}/01_targets/reference_set.tsv")),
         ("and 02_same_protein_pockets/same_protein_pockets.tsv sha256", common.sha256_file(f"{ROOT}/02_same_protein_pockets/same_protein_pockets.tsv")),
         ("ChEMBL actives", f"target types {s1.TARGET_TYPES}; binding assays; types {s1.TYPES}; relation '='; pChEMBL >= {s1.PCHEMBL}; assay confidence {s1.CONFIDENCE}"),
         ("ChEMBL downloads (cache/chembl/actives)", f"{len(acts)} activity files, {min(map(day, acts))} to {max(map(day, acts))}; service release on {day(common.CACHE + '/chembl/actives/status.json.gz')}: {chembl['chembl_db_version']} ({chembl['chembl_release_date']})"),
         ("shared ligand", f"Tanimoto >= {s2.TANIMOTO}, Morgan radius {s2.RADIUS}, {s2.BITS} bits"),
         ("shared PDB ligand", f"drug-like components (>= {s6.MIN_HEAVY} heavy atoms; shared_code/ligand_classes.py) in contact with >= 3 pocket residues of both targets; same ligand: identical or Tanimoto >= {s6.TANIMOTO}"),
         ("ECOD", "; ".join(ln.strip("# \n") for ln in list(open(ecod))[1:3]) + f"; file sha256 {common.sha256_file(ecod)}; level: X group"),
         ("sequence-related", f"Smith-Waterman BLOSUM62 11/1; E-value <= {s4.EVALUE:g} with lambda {s4.LAMBDA}, K {s4.K}, database {s4.DB_RESIDUES:g} residues"),
         ("same site", f"US-align on the residues within {s5.REGION} A of the pocket; pocket CA within {s5.DIST} A; both fractions >= {s5.FRAC}"),
         ("software", "python " + sys.version.split()[0] + "; " + "; ".join(f"{m} {importlib.import_module(m).__version__}" for m in ("numpy", "scipy", "pandas", "gemmi", "parasail", "rdkit"))
          + "; " + os.popen(f"{s5.USALIGN} -h 2>&1 | grep -m1 -i version").read().strip())]
for p in sorted(glob.glob(f"{HERE}/scripts/*.py")) + [f"{ROOT}/shared_code/common.py", f"{ROOT}/shared_code/ligand_classes.py", f"{HERE}/run.sh"] + sorted(glob.glob(f"{HERE}/intermediate/*.tsv")) + sorted(glob.glob(f"{HERE}/intermediate/*.npz")):
    lines.append((os.path.relpath(p, ROOT) + " sha256", common.sha256_file(p)))
with open(f"{HERE}/target_pairs.VERSION.txt", "w") as f:
    f.writelines(f"{k}: {v}\n" for k, v in lines)
print(open(f"{HERE}/target_pairs.VERSION.txt").read())
