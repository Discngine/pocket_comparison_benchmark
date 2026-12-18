#!/bin/bash
# Set 1 of the benchmark: for every target, the other PDB structures of the same protein that hold the reference pocket.
# Run from the repository root:  ./02_same_protein_pockets/run.sh <version> [processes]     (see 02_same_protein_pockets/README.md)
# Input: 01_targets/reference_set.tsv. Output: 02_same_protein_pockets/same_protein_pockets.tsv (+ structures.sha256.tsv, same_protein_pockets.VERSION.txt).
set -euo pipefail
VERSION=${1:?usage: ./02_same_protein_pockets/run.sh <version> [processes]}
PY=.pixi/envs/default/bin/python
chmod -f u+w 02_same_protein_pockets/same_protein_pockets.tsv 02_same_protein_pockets/structures.sha256.tsv 02_same_protein_pockets/same_protein_pockets.VERSION.txt 02_same_protein_pockets/run.log 2>/dev/null || true
{
echo "02_same_protein_pockets/run.sh $VERSION, started $(date -u +%FT%TZ)"
$PY 02_same_protein_pockets/scripts/1_reference_pockets.py     # reference pockets in author / mmCIF / UniProt numbering
$PY 02_same_protein_pockets/scripts/2_same_protein_structures.py   # entities of the target's accession whose sequence holds the pocket
$PY 02_same_protein_pockets/scripts/3_pockets_in_structures.py ${2:-16}   # pocket residues in the coordinates of every chain (downloads the entries)
$PY 02_same_protein_pockets/scripts/4_conformations.py              # one chain per conformation of an entry; clustering trees and clusters per target
$PY 02_same_protein_pockets/scripts/5_write_table.py                # final table same_protein_pockets.tsv (clusters at 1.0 A) and checksums of its structures
$PY 02_same_protein_pockets/scripts/6_version_record.py "$VERSION"  # same_protein_pockets.VERSION.txt
echo "finished $(date -u +%FT%TZ)"
} 2>&1 | tee 02_same_protein_pockets/run.log
chmod a-w 02_same_protein_pockets/same_protein_pockets.tsv 02_same_protein_pockets/structures.sha256.tsv 02_same_protein_pockets/same_protein_pockets.VERSION.txt 02_same_protein_pockets/run.log
