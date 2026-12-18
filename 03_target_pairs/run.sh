#!/bin/bash
# Stage 3 of the benchmark: similar / decoy / excluded for every pair of targets.
# Run from the repository root:  ./03_target_pairs/run.sh <version> [processes]     (see 03_target_pairs/README.md)
# Input: 01_targets/reference_set.tsv and files of 02_same_protein_pockets/. Output: 03_target_pairs/target_pairs.tsv
# (+ target_pairs.VERSION.txt). Takes about 35 minutes on 19 processes, nearly all of it in step 2.
set -euo pipefail
V=${1:?usage: ./03_target_pairs/run.sh <version> [processes]}
N=${2:-8}
PY=.pixi/envs/default/bin/python
chmod -f u+w 03_target_pairs/target_pairs.tsv 03_target_pairs/target_pairs.VERSION.txt 03_target_pairs/run.log 2>/dev/null || true
{
echo "03_target_pairs/run.sh $V, started $(date -u +%FT%TZ)"
$PY 03_target_pairs/scripts/1_chembl_actives.py 4          # ChEMBL active compounds of each target (download, kept in cache/)
$PY 03_target_pairs/scripts/2_shared_ligands.py $N         # per pair: a ligand in common?
$PY 03_target_pairs/scripts/3_ecod_domains.py              # ECOD group of the domain holding each reference pocket
$PY 03_target_pairs/scripts/4_sequence_similarity.py       # per pair: sequence similarity
$PY 03_target_pairs/scripts/5_site_correspondence.py $N    # same ECOD group: are the two reference pockets the same site?
$PY 03_target_pairs/scripts/6_shared_pdb_ligands.py       # per pair: the same drug-like ligand bound in both pockets in the PDB?
$PY 03_target_pairs/scripts/7_target_pairs.py              # target_pairs.tsv: one label per pair
$PY 03_target_pairs/scripts/8_version_record.py "$V"       # target_pairs.VERSION.txt
echo "finished $(date -u +%FT%TZ)"
} 2>&1 | tee 03_target_pairs/run.log
chmod a-w 03_target_pairs/target_pairs.tsv 03_target_pairs/target_pairs.VERSION.txt 03_target_pairs/run.log
