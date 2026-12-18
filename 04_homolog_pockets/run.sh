#!/bin/bash
# Stage 4 of the benchmark: pockets of homologous proteins outside the target list (part of the actives of set 3).
# Run from the repository root:  ./04_homolog_pockets/run.sh <version> [processes]     (see 04_homolog_pockets/README.md)
# Needs the program mmseqs (MMseqs2) on the PATH.
# Input: 02_same_protein_pockets/intermediate/1_reference_pockets.tsv. Output: 04_homolog_pockets/homolog_pockets.tsv.
set -euo pipefail
V=${1:?usage: ./04_homolog_pockets/run.sh <version> [processes]}
N=${2:-8}
PY=.pixi/envs/default/bin/python
OUT="homolog_pockets.tsv structures.sha256.tsv homolog_pockets.VERSION.txt run.log"
for f in $OUT; do chmod -f u+w 04_homolog_pockets/$f 2>/dev/null || true; done
{
echo "04_homolog_pockets/run.sh $V, started $(date -u +%FT%TZ)"
$PY 04_homolog_pockets/scripts/1_sequence_search.py $N           # PDB entities similar in sequence to each target (local MMseqs2 search of pdb_seqres)
$PY 04_homolog_pockets/scripts/2_homolog_entities.py $N          # other proteins outside the target list with the pocket fully mapped
$PY 04_homolog_pockets/scripts/3_pockets_in_structures.py $N     # the mapped pocket in the coordinates (downloads the entries)
$PY 04_homolog_pockets/scripts/4_homolog_pockets.py              # homolog_pockets.tsv: one chain per conformation of an entry
$PY 04_homolog_pockets/scripts/5_version_record.py "$V"          # version record, checksums of the structures
echo "finished $(date -u +%FT%TZ)"
} 2>&1 | tee 04_homolog_pockets/run.log
for f in $OUT; do chmod a-w 04_homolog_pockets/$f; done
