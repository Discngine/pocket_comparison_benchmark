#!/bin/bash
# Stage 7 of the benchmark: the five sets, each as queries with their actives and decoys.
# Run from the repository root:  ./07_benchmark_sets/run.sh <version>     (see 07_benchmark_sets/README.md; about 1 minute)
# Input: 02_same_protein_pockets/same_protein_pockets.tsv 03_target_pairs/target_pairs.tsv, 04_homolog_pockets/homolog_pockets.tsv,
#        05_same_ligand_pockets (its final tables), 06_tough_m1/tough_m1_pairs.tsv.gz. Nothing is downloaded.
set -euo pipefail
V=${1:?usage: ./07_benchmark_sets/run.sh <version>}
PY=.pixi/envs/default/bin/python
OUT="pockets.tsv queries.tsv set1.tsv.gz set2.tsv.gz set3.tsv.gz set4_queries.tsv set4_actives.tsv.gz set4_decoys.tsv.gz set5.tsv.gz benchmark_sets.VERSION.txt run.log"
for f in $OUT; do chmod -f u+w 07_benchmark_sets/$f 2>/dev/null || true; done
{
echo "07_benchmark_sets/run.sh $V, started $(date -u +%FT%TZ)"
$PY 07_benchmark_sets/scripts/1_write_sets.py             # pockets.tsv, queries.tsv, set1..5.tsv.gz
$PY 07_benchmark_sets/scripts/2_version_record.py "$V"    # benchmark_sets.VERSION.txt
echo "finished $(date -u +%FT%TZ)"
} 2>&1 | tee 07_benchmark_sets/run.log
for f in $OUT; do chmod a-w 07_benchmark_sets/$f; done
