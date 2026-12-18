#!/bin/bash
# Rebuilds the whole benchmark, stage by stage, in order. Run from the repository root:
#     ./rebuild_all.sh <targets> <pockets> <pairs> <homologs> <same-ligand> <tough-m1> <sets version> [processes]
#     e.g. ./rebuild_all.sh v2 v1 v2 v1 v5 v1 v9 19      (needs mmseqs for stage 4, docker for stages 1 and 5; 35 minutes)
# Each stage can also be run on its own with its run.sh; a stage needs the final files of the stages before it.
# Downloads are kept in cache/ and structures/, so a rerun does not query the databases again and gives the same files.
set -euo pipefail
N=${8:-8}
./01_targets/run.sh "${1:?targets version}" "$N"                 # -> 01_targets/reference_set.tsv
./02_same_protein_pockets/run.sh "${2:?pockets version}" "$N"    # -> 02_same_protein_pockets/same_protein_pockets.tsv
./03_target_pairs/run.sh "${3:?pairs version}" "$N"                 # -> 03_target_pairs/target_pairs.tsv
./04_homolog_pockets/run.sh "${4:?homologs version}" "$N"        # -> 04_homolog_pockets/homolog_pockets.tsv
./05_same_ligand_pockets/run.sh "${5:?same-ligand version}" "$N" # -> 05_same_ligand_pockets/same_ligand_sites.tsv, same_ligand_pockets.tsv ...
./06_tough_m1/run.sh "${6:?tough-m1 version}" 4                  # -> 06_tough_m1/tough_m1_pockets.tsv, tough_m1_pairs.tsv.gz
./07_benchmark_sets/run.sh "${7:?sets version}"                  # -> 07_benchmark_sets/sets 1 to 5
