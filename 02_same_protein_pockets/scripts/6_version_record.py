"""Set 1, step 6: version record of set 1: what it is and what it was made from. Chooses nothing.

Output: 02_same_protein_pockets/same_protein_pockets.VERSION.txt   version, time, checksums of same_protein_pockets.tsv, of the reference set it starts from,
                                             of the structure list, of every script and intermediate file; the
                                             thresholds; the dates of the RCSB queries and downloads; software versions
Usage: .pixi/envs/default/bin/python 02_same_protein_pockets/scripts/6_version_record.py <version>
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

HERE = f"{ROOT}/02_same_protein_pockets"
day = lambda t: time.strftime("%Y-%m-%d", time.gmtime(t))  # noqa: E731


def span(paths):
    t = [os.path.getmtime(p) for p in paths]
    return f"{len(t)} files, {day(min(t))} to {day(max(t))}"


S = common.read_tsv(f"{HERE}/same_protein_pockets.tsv", text=("label_chain", "auth_chain", "ligands", "auth_res"))
s3, s4 = importlib.import_module("3_pockets_in_structures"), importlib.import_module("4_conformations")
cut = [ln.split('"')[1] for ln in open(f"{HERE}/scripts/5_write_table.py") if ln.startswith('CUT = "')][0]
pdbs = sorted(S.pdb.unique())
lines = [("version", sys.argv[1]), ("written_utc", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())),
         ("same_protein_pockets.tsv sha256", common.sha256_file(f"{HERE}/same_protein_pockets.tsv")),
         ("same_protein_pockets.tsv content", f"{len(S)} pockets, {S.pdb.nunique()} PDB entries, {S.target.nunique()} targets, {len(S[S.representative])} conformational clusters"),
         ("starts from 01_targets/reference_set.tsv sha256", common.sha256_file(f"{ROOT}/01_targets/reference_set.tsv")),
         ("structures.sha256.tsv sha256", common.sha256_file(f"{HERE}/structures.sha256.tsv")),
         ("entry quality rule", f"method one of {common.METHODS}, resolution <= {common.MAX_RES} A"),
         ("pocket residues not modelled, at most", f"{s3.MAX_NOT_MODELLED:.0%} of the pocket"),
         ("pocket residues without full side chain, at most", f"{s3.MAX_INCOMPLETE:.0%} of the modelled pocket residues; backbone {sorted(s3.BACKBONE)} required"),
         ("chains of one entry are one conformation below", f"{s4.SAME_CONFORMATION} A"),
         ("distance", "mean absolute difference of the pocket CA-CA distance matrices, residues modelled in both"),
         ("clustering", f"average linkage (scipy), cut at {cut} A"),
         ("RCSB search results, entities per accession (cache/rcsb/entities_of_accession)", span([f"{common.CACHE}/rcsb/entities_of_accession/{a}.json.gz" for a in sorted(S.target.unique())])),
         ("RCSB entity data (cache/rcsb/entity_info_own_entities.json.gz)", day(os.path.getmtime(f"{common.CACHE}/rcsb/entity_info_own_entities.json.gz"))),
         ("structure files used (structures/, from files.rcsb.org)", span([f"{common.STRUCTURES}/{p.lower()}.cif.gz" for p in pdbs])),
         ("software", "python " + sys.version.split()[0] + "; " + "; ".join(f"{m} {importlib.import_module(m).__version__}" for m in ("numpy", "scipy", "pandas", "gemmi", "parasail")))]
for p in sorted(glob.glob(f"{HERE}/scripts/*.py")) + [f"{ROOT}/shared_code/common.py", f"{ROOT}/shared_code/fpocket_local.py", f"{HERE}/run.sh"] + sorted(glob.glob(f"{HERE}/intermediate/*")):
    lines.append((os.path.relpath(p, ROOT) + " sha256", common.sha256_file(p)))
with open(f"{HERE}/same_protein_pockets.VERSION.txt", "w") as f:
    f.writelines(f"{k}: {v}\n" for k, v in lines)
print(open(f"{HERE}/same_protein_pockets.VERSION.txt").read())
