#!/bin/bash
# Target stage of the benchmark: from DUD-E and ChEMBL to the reference set. Run from the repository root (see 01_targets/README.md).
# Final output: 01_targets/reference_set.tsv, four columns: accession, pdb, chain, residues (author residue numbers of the pocket),
#               with its version record 01_targets/reference_set.VERSION.txt.
# Everything else it writes is intermediate, in 01_targets/intermediate/. The log of the run is 01_targets/run.log.
# Inputs: inputs/dude_targets.tsv; downloaded and kept: DUD-E files, ChEMBL, UniProt, RCSB query results and the wwPDB
#         ligand dictionary in cache/, the mmCIF files in structures/. Needs docker (fpocket image pinned in
#         shared_code/fpocket_local.py) and the pixi environment.
# Usage: ./01_targets/run.sh <version> [threads]
set -euo pipefail
V=${1:?version, e.g. v1}
N=${2:-9}                                         # worker threads
PY=.pixi/envs/default/bin/python
OUT="01_targets/reference_set.tsv 01_targets/reference_set.VERSION.txt 01_targets/run.log"
chmod -f u+w $OUT 2>/dev/null || true        # the final files are kept read-only between runs
{
echo "01_targets/run.sh $V, started $(date -u +%FT%TZ)"
$PY 01_targets/scripts/1_dude_seeds.py              # DUD-E: entry, ligand copy, chain, accession of each DUD-E target
$PY 01_targets/scripts/2_chembl_drug_targets.py     # ChEMBL: drug - protein pairs from the drug mechanisms
$PY 01_targets/scripts/3_drug_structures.py $N      # PDB: structures in which such a drug is bound to its protein
$PY 01_targets/scripts/4_select_reference.py $N     # per protein: first seed structure that passes all checks
$PY 01_targets/scripts/5_target_list.py             # proteins with a reference and >= 5 entries holding the pocket
$PY 01_targets/scripts/6_reference_pockets.py       # reference_set.tsv: the final file (accession, pdb, chain, residues)
$PY 01_targets/scripts/7_version_record.py $V       # version record and checksums
echo "finished $(date -u +%FT%TZ)"
} 2>&1 | tee 01_targets/run.log
chmod a-w $OUT
