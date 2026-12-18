# Pocket comparison benchmark

Pocket-comparison benchmark, built from public sources by scripts only (no hand-picked entry, no manual correction).

## What it contains

Five benchmark sets. Sets 1 to 4 are lists of query pockets, each with its **actives** and its **decoys**; set 5 is a
published list of pocket pairs labelled active or decoy.

| Set | Actives of a query pocket | Decoys |
|---|---|---|
| 1 | pockets of the same protein in the same conformational cluster | all pockets of the decoy targets of its protein |
| 2 | pockets of the same protein in its other conformational clusters | same |
| 3 | pockets of other proteins with the same site: related targets of the list (same ECOD group, site checked by superposition) and homologous proteins outside the list (pocket mapped by sequence alignment) | same |
| 4 | pockets holding the same drug-like ligand (at least 20 heavy atoms) on unrelated proteins, with as actives also those sites in the proteins' other structures; symmetric (every ligand-bound active is a query) | ligand pockets of the targets unrelated to the query's protein and to the proteins of its actives |
| 5 | TOUGH-M1 as published (ligand-similarity pairs of an external data set) | as published |

A target B is a decoy target of A if their pocket domains are both classified in ECOD and in different X groups, their
sequences show no significant similarity, they share no ChEMBL ligand, and no drug-like ligand is bound in both
pockets in the PDB. Pairs that are neither similar nor decoy are excluded: they are never compared.

## The stages, in the order they are run

| Stage | Folder | Builds | Final file | State |
|---|---|---|---|---|
| 1 | `01_targets/` | which proteins, and which pocket on each | `reference_set.tsv`: 204 targets, one reference pocket each | frozen, v2 |
| 2 | `02_same_protein_pockets/` | that pocket in the target's other PDB structures, with conformational clusters | `same_protein_pockets.tsv`: 13,222 pockets, 360 clusters | frozen, v1 |
| 3 | `03_target_pairs/` | relation between every pair of targets: similar, decoy or excluded | `target_pairs.tsv` | v2, 2026-12-18 (14,554 decoy, 1,995 similar, 4,157 excluded pairs) |
| 4 | `04_homolog_pockets/` | the pocket in homologous proteins outside the target list (local sequence search, pocket mapped by alignment, read in the structures) | `homolog_pockets.tsv`: 30,305 pockets, 1,300 proteins | v1, 2026-12-18 |
| 5 | `05_same_ligand_pockets/` | ligand sites: pockets around the targets' drug-like ligands anywhere in the PDB, the same sites in other structures, active sites and decoy targets | `same_ligand_sites.tsv` (929 sites), `same_ligand_pockets.tsv`, `same_ligand_site_pockets.tsv` (69,792) | v5, 2026-12-18 |
| 6 | `06_tough_m1/` | the published TOUGH-M1 set converted to the benchmark's formats | `tough_m1_pockets.tsv` (7,524), `tough_m1_pairs.tsv.gz` (1,061,926 pairs) | v1, 2026-12-18 |
| 7 | `07_benchmark_sets/` | sets 1 to 5: queries, actives and decoys, from the final files of stages 2 to 6 | `set1.tsv.gz`, `set2`, `set3`, `set4_*` (three tables), `set5.tsv.gz` (+ `pockets.tsv`, `queries.tsv`) | v9, 2026-12-18 |

The stages are run in this order; a stage reads the final and some intermediate tables of the stages before it, so a
rebuild starts at stage 1 (or at the first stage that changed).

## How to rebuild

From the repository root, with docker and the pixi environment (`.pixi/`):

    ./rebuild_all.sh v2 v1 v2 v1 v5 v1 v9 19  # all stages in order, one version per stage, then [processes]

or one stage at a time, in order:

    ./01_targets/run.sh v2 19
    ./02_same_protein_pockets/run.sh v1 19
    ./03_target_pairs/run.sh v2 19
    ./04_homolog_pockets/run.sh v1 19      # needs the program mmseqs
    ./05_same_ligand_pockets/run.sh v5 19
    ./06_tough_m1/run.sh v1 4
    ./07_benchmark_sets/run.sh v9

The protocol is a rebuild from scratch: the scripts download what they need from the public databases. The databases
change, so a rebuild on another day gives other tables; the tables of this repository are the reference, and the
version record of each stage lists the dates, releases and checksums of what was used. On the machine of the build
everything downloaded is kept (`cache/`, `structures/`), and with these folders a rerun queries nothing and gives
byte-identical tables.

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
| `cache/` | what the databases answered when the benchmark was built, by source (6 GB, not in git; layout below). With it a rebuild queries nothing and gives the same tables; without it the scripts query the live services |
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
`./rebuild_all.sh v2 v1 v2 v1 v5 v1 v9 19` then rewrites every output (35 minutes on 19 processes). Run on 2026-12-18,
it gave back every table byte for byte.

## Sources and licences

The scripts are under the MIT licence (`LICENSE`). The tables are licensed under CC BY-SA 4.0 (`LICENSE-DATA.md`); the share-alike term comes from ChEMBL.

| Source | Used for | Version used | Licence at the source | Citation |
|---|---|---|---|---|
| DUD-E | 102 target names, their reference entries and ligands (stage 1) | files as served in 2026-12 | "free to use" (dude.docking.org) | Mysinger et al., J. Med. Chem. 55:6582 (2012) |
| ChEMBL | drug mechanisms (stage 1); binding data for the shared-ligand test (stage 3) | release named in the version records of stages 1 and 3 | CC BY-SA 3.0 Unported | Zdrazil et al., Nucleic Acids Res. 52:D1180 (2024) |
| wwPDB / RCSB PDB | structures, chemical component dictionary, chain sequences, search and data services (all stages) | downloads of 2026-12-10 to 2026-12-18, checksums in the `structures.sha256.tsv` files | CC0 1.0 | Berman et al., Nat. Struct. Biol. 10:980 (2003); Burley et al., Nucleic Acids Res. 51:D488 (2023) |
| PDBe | list of cofactor-like components (stages 3, 5) | download of 2026-12-18 | EMBL-EBI terms of use | Mukhopadhyay et al., Bioinformatics 35:3510 (2019) |
| UniProt | sequences, names, current accessions (stages 1 to 5) | downloads of 2026-12 | CC BY 4.0 | The UniProt Consortium, Nucleic Acids Res. 53:D609 (2025) |
| ECOD | domain classification, X groups (stages 1, 3, 5) | v296 (2026-12-10) | no licence stated on the ECOD site; cite | Cheng et al., PLoS Comput. Biol. 10:e1003926 (2014) |
| TOUGH-M1 | set 5, unchanged (stage 6) | Harvard Dataverse doi:10.7910/DVN/L7H7JJ | CC0 1.0 | Govindaraj and Brylinski, BMC Bioinformatics 19:91 (2018) |

Programs: fpocket (Le Guilloux et al., BMC Bioinformatics 10:168, 2009; docker image pinned by digest), MMseqs2
(Steinegger and Soeding, Nat. Biotechnol. 35:1026, 2017), US-align (Zhang et al., Nat. Methods 19:1109, 2022), RDKit,
gemmi (Wojdyr, J. Open Source Softw. 7:4200, 2022), parasail (Daily, BMC Bioinformatics 17:81, 2016).
