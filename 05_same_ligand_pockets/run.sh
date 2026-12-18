#!/bin/bash
# Stage 5 of the benchmark: pockets around the drug-like ligands of the targets, and around the same ligands in unrelated
# proteins, grouped into sites (queries, actives and decoy pockets of set 4).
# Run from the repository root:  ./05_same_ligand_pockets/run.sh <version> [processes]     (see 05_same_ligand_pockets/README.md)
# Input: 02_same_protein_pockets/same_protein_pockets.tsv, 03_target_pairs (ECOD groups, sequence statistic).
# Output: 05_same_ligand_pockets/same_ligand_sites.tsv, same_ligand_pockets.tsv, same_ligand_site_pockets.tsv,
#         same_ligand_active_sites.tsv, same_ligand_decoy_targets.tsv.
set -euo pipefail
V=${1:?usage: ./05_same_ligand_pockets/run.sh <version> [processes]}
N=${2:-8}
PY=.pixi/envs/default/bin/python
OUT="same_ligand_sites.tsv same_ligand_pockets.tsv same_ligand_active_sites.tsv same_ligand_decoy_targets.tsv same_ligand_site_pockets.tsv structures.sha256.tsv same_ligand_pockets.VERSION.txt run.log"
for f in $OUT; do chmod -f u+w 05_same_ligand_pockets/$f 2>/dev/null || true; done
{
echo "05_same_ligand_pockets/run.sh $V, started $(date -u +%FT%TZ)"
$PY 05_same_ligand_pockets/scripts/1_target_ligands.py            # ligand classes; the drug-like ligands in the targets' pockets
$PY 05_same_ligand_pockets/scripts/2_same_ligand_entries.py $N    # near-identical components; all PDB entries holding them
$PY 05_same_ligand_pockets/scripts/3_ligand_pockets.py $N         # the pocket around every ligand copy (downloads the entries)
$PY 05_same_ligand_pockets/scripts/4_pocket_proteins.py           # protein, ECOD group, target of each ligand pocket
$PY 05_same_ligand_pockets/scripts/5_sites.py $N                   # ligand sites, active sites (same ligand, unrelated protein), decoy targets
$PY 05_same_ligand_pockets/scripts/6_site_structures.py $N      # the other structures of the proteins that hold an active; site mapped by alignment
$PY 05_same_ligand_pockets/scripts/7_site_pockets.py $N         # those sites in the coordinates (downloads the entries)
$PY 05_same_ligand_pockets/scripts/8_version_record.py "$V"       # version record, checksums
echo "finished $(date -u +%FT%TZ)"
} 2>&1 | tee 05_same_ligand_pockets/run.log
for f in $OUT; do chmod a-w 05_same_ligand_pockets/$f; done
