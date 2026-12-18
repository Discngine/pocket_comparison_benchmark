#!/bin/bash
# Stage 6 of the benchmark: the published TOUGH-M1 data set in the file formats of this benchmark (set 5).
# Run from the repository root:  ./06_tough_m1/run.sh <version> [processes]     (see 06_tough_m1/README.md)
# Input: none from the other stages; the published files are downloaded into cache/tough_m1/ if absent.
# Output: 06_tough_m1/tough_m1_pockets.tsv, tough_m1_pairs.tsv.gz; the structures in structures_tough_m1/.
set -euo pipefail
V=${1:?usage: ./06_tough_m1/run.sh <version> [processes]}
N=${2:-4}
PY=.pixi/envs/default/bin/python
OUT="tough_m1_pockets.tsv tough_m1_pairs.tsv.gz structures.sha256.tsv tough_m1.VERSION.txt run.log"
for f in $OUT; do chmod -f u+w 06_tough_m1/$f 2>/dev/null || true; done
{
echo "06_tough_m1/run.sh $V, started $(date -u +%FT%TZ)"
$PY 06_tough_m1/scripts/1_convert.py $N                # pockets, pairs and one mmCIF per entry
$PY 06_tough_m1/scripts/2_version_record.py "$V"       # version record, checksums
echo "finished $(date -u +%FT%TZ)"
} 2>&1 | tee 06_tough_m1/run.log
for f in $OUT; do chmod a-w 06_tough_m1/$f; done
