# benchmark_v2

Pocket-comparison benchmark, built from public sources by scripts only (no hand-picked entry, no manual correction).

## What it contains

Five benchmark sets. Each set is a list of query pockets, each with its **actives** and its **decoys**.

| Set | Actives of a query pocket | Decoys |
|---|---|---|
| 1 | pockets of the same protein in the same conformational cluster | all pockets of the decoy targets of its protein |
| 2 | pockets of the same protein in its other conformational clusters | same |
| 3 | pockets of other proteins with the same site: related targets of the list (same ECOD group, site checked by superposition) and homologous proteins outside the list (pocket mapped by sequence alignment) | same |
| 4 | pockets holding the same drug-like ligand on unrelated proteins, with as actives also those sites in the proteins' other structures; symmetric (every ligand-bound active is a query) | ligand pockets of the targets unrelated to the query's protein |
| 5 | TOUGH-M1 as published (ligand-similarity pairs of an external data set) | as published |

A target B is a decoy target of A if their pocket domains are in different ECOD X groups, their sequences show no
significant similarity, and they share no ChEMBL ligand.

## The stages, in the order they are run

| Stage | Folder | Builds | Final file | State |
|---|---|---|---|---|
| 1 | `01_targets/` | which proteins, and which pocket on each | `reference_set.tsv`: 204 targets, one reference pocket each | frozen, v2 |
| 2 | `02_same_protein_pockets/` | that pocket in the target's other PDB structures, with conformational clusters | `same_protein_pockets.tsv`: 13,222 pockets, 360 clusters | frozen, v1 |
| 3 | `03_target_pairs/` | relation between every pair of targets: similar, decoy or excluded | `target_pairs.tsv` | v1, 2026-12-17 (14,767 decoy, 1,995 similar, 3,944 excluded pairs) |
| 4 | `04_homolog_pockets/` | the pocket in homologous proteins outside the target list (local sequence search, pocket mapped by alignment, read in the structures) | `homolog_pockets.tsv`: 30,305 pockets, 1,300 proteins | v1, 2026-12-18 |
| 5 | `05_same_ligand_pockets/` | ligand sites: pockets around the targets' drug-like ligands anywhere in the PDB, the same sites in other structures, active sites and decoy targets | `same_ligand_sites.tsv` (2,258 sites), `same_ligand_pockets.tsv`, `same_ligand_site_pockets.tsv` (230,468) | v4, 2026-12-18 |
| 6 | `06_tough_m1/` | the published TOUGH-M1 set converted to the benchmark's formats | `tough_m1_pockets.tsv` (7,524), `tough_m1_pairs.tsv.gz` (1,061,926 pairs) | v1, 2026-12-18 |
| 7 | `07_benchmark_sets/` | sets 1 to 5: queries, actives and decoys, from the final files of stages 2 to 6 | `set1.tsv.gz`, `set2`, `set3`, `set4_*` (three tables), `set5.tsv.gz` (+ `pockets.tsv`, `queries.tsv`) | v8, 2026-12-18 |

A stage reads only the final files of the stages before it (stage 3 also reads two intermediate tables of stage 2).

## How to rebuild

From `benchmark_v2/`, with docker and the pixi environment (`.pixi/`):

    ./rebuild_all.sh v2 v1 v1 v1 v4 v1 v8 19  # all stages in order, one version per stage, then [processes]

or one stage at a time, in order:

    ./01_targets/run.sh v2 19
    ./02_same_protein_pockets/run.sh v1 19
    ./03_target_pairs/run.sh v1 19
    ./04_homolog_pockets/run.sh v1 19      # needs the program mmseqs
    ./05_same_ligand_pockets/run.sh v4 19
    ./06_tough_m1/run.sh v1 4
    ./07_benchmark_sets/run.sh v8

Everything downloaded is kept (`cache/`, `structures/`), so a rerun does not query the databases again and gives
byte-identical files. With an empty cache a rerun queries the databases as they are on that day, and the result can
differ; the version record of each stage lists the checksums and download dates of what was used.

## Inside every stage folder

| | |
|---|---|
| `README.md` | what the stage builds and the table of its steps |
| `run.sh` | runs the steps in order; writes `run.log` |
| `scripts/` | one numbered script per step |
| `intermediate/` | one output per step, numbered like its script |
| final table, `*.VERSION.txt` | the result of the stage and its version record (time, thresholds, checksums) |

## The other folders

| Folder | Content |
|---|---|
| `shared_code/` | code used by several stages: `common.py` (downloads, sequences, structures), `fpocket_local.py` (local fpocket run, image pinned by digest) |
| `inputs/` | `dude_targets.tsv`, the 102 DUD-E target names: the only hand-given input |
| `structures/` | the PDB mmCIF files, downloaded from RCSB (51,942 files, 12 GB); every one is read by the build. Not in git |
| `structures_tough_m1/` | the 7,524 TOUGH-M1 entries as mmCIF, written by stage 6 (0.3 GB). Not in git |
| `cache/` | what the databases answered when the benchmark was built, by source (6 GB, not in git; layout below). With it a rebuild queries nothing and gives the same files; without it the scripts query the live services and the result will differ |
| `docs/` | not part of the build: `methods_protocol.html` (rules of stage 1), 3D viewers of the reference pockets, the conformational clusters and the site pairs |
| `pixi.toml`, `pixi.lock`, `.pixi/` | the Python environment (`pixi install` recreates it from the lock file) |

`cache/` by source:

| Folder | Content | Used by stage |
|---|---|---|
| `dude/` | DUD-E files of the 102 targets | 1 |
| `chembl/drug_mechanisms/` | ChEMBL drug mechanisms, their targets and molecules | 1 |
| `chembl/actives/` | ChEMBL binding data of the targets | 3 |
| `wwpdb/` | `components.cif.gz` (the ligand dictionary, one copy for all stages), `comp_inchikey.json.gz` (read from it), `pdb_seqres.txt.gz` (sequences of all PDB chains) | 1, 4, 5 |
| `pdbe/` | `cofactors.json`, the PDBe cofactor list | 5 |
| `rcsb/` | answers of the RCSB search and data services: entities of an accession, entries holding a component, entity annotations | 1, 2, 4, 5 |
| `uniprot/` | `sequence/`, `name/`, `current_accession/` per accession | 1 to 5 |
| `ecod/` | the ECOD domain list (v296) | 1, 3, 5 |
| `tough_m1/` | the published TOUGH-M1 files | 6 |
| `fpocket/` | stored fpocket results, one folder per ligand copy | 1, 5 |

**In git** (see `.gitignore`): scripts, runners, `inputs/`, the final tables with their version records, and the READMEs
(about 155 MB). Not in git: `cache/`, `structures/`, `structures_tough_m1/`, the `intermediate/` folder and `run.log` of
every stage (rewritten by a rebuild), `docs/` and the environment.

**To reproduce** one needs: the code (the stage folders without their outputs, `shared_code/`, `inputs/`, `rebuild_all.sh`,
`pixi.toml`, `pixi.lock`), the data (`cache/`, `structures/`; `structures_tough_m1/` is rewritten by stage 6), and three programs: pixi, docker (fpocket image, pinned by
digest in `shared_code/fpocket_local.py`) and MMseqs2 (version in `04_homolog_pockets/homolog_pockets.VERSION.txt`).
`./rebuild_all.sh v2 v1 v1 v1 v4 v1 v8 19` then rewrites every output (35 minutes on 19 processes). Run on 2026-12-18,
it gave back every table byte for byte.

`../benchmark_set/` (the 96-target build of 2026-11-16) is not touched by anything here.
