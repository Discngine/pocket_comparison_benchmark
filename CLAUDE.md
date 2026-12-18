# CLAUDE.md

Guide to this repository for an assistant (or a new reader). `README.md` is the user-facing description and the
source of the numbers; this file says where things are and which conventions hold.

## What this is

A pocket-comparison benchmark built from public sources by scripts only. It produces five **sets**; a set is a list
of query pockets, each with its **actives** and its **decoys**.

| Set | Actives of a query | Material from |
|---|---|---|
| 1 | same protein, same conformational cluster | stage 2 |
| 2 | same protein, other conformational clusters | stage 2 |
| 3 | other proteins with the same site: related targets and homologs | stages 3, 4 |
| 4 | same drug-like ligand (>= 20 heavy atoms) on an unrelated protein | stage 5 |
| 5 | TOUGH-M1 as published | stage 6 |

Vocabulary used everywhere: a **target** is one of the 204 proteins of `01_targets/reference_set.tsv`; a **pocket** is
a list of residues of one chain of one structure; a **set** always means queries + actives + decoys (never a pool of
pockets); a **site** (stage 5) is one location of a ligand on one protein.

## Layout

    01_targets/ ... 07_benchmark_sets/   the stages, numbered in run order
    shared_code/                         common.py (downloads, sequences, structures, alignment)
                                         ligand_classes.py (which PDB components are drug-like ligands)
                                         fpocket_local.py (the pocket definition: fpocket explicit pocket, docker)
    inputs/dude_targets.tsv              the only hand-given input
    rebuild_all.sh                       runs the seven stages in order
    pixi.toml, pixi.lock                 Python environment
    cache/                 NOT IN GIT    what the databases answered at build time, by source, + fpocket results
    structures/            NOT IN GIT    PDB mmCIF files
    structures_tough_m1/   NOT IN GIT    TOUGH-M1 entries as mmCIF (written by stage 6)

Every stage folder has the same content:

    README.md            what the stage builds, its rules, the table of its steps, the columns of its files
    run.sh               ./0N_name/run.sh <version> [processes], run from the repository root
    scripts/N_name.py    one script per step, numbered in run order; the header of each states input, output, rules
    intermediate/        one table per step, numbered like its script (not in git)
    <final tables>       the result of the stage (in git, read-only between runs)
    *.VERSION.txt        version, date, thresholds, checksums of inputs, scripts and outputs
    run.log              log of the last run (not in git)

| Stage | Builds | Final files |
|---|---|---|
| `01_targets` | the targets and one reference pocket each (DUD-E + ChEMBL drugs, fpocket) | `reference_set.tsv` |
| `02_same_protein_pockets` | the reference pocket in the target's other structures; conformational clusters | `same_protein_pockets.tsv` |
| `03_target_pairs` | every pair of targets: similar, decoy or excluded (ECOD, sequence, ChEMBL ligands, site superposition) | `target_pairs.tsv` |
| `04_homolog_pockets` | the pocket in homologs outside the target list (MMseqs2 search, mapping by alignment) | `homolog_pockets.tsv` |
| `05_same_ligand_pockets` | ligand sites, their active sites and decoy targets, the sites in other structures | `same_ligand_*.tsv` |
| `06_tough_m1` | TOUGH-M1 converted to the formats used here | `tough_m1_pockets.tsv`, `tough_m1_pairs.tsv.gz` |
| `07_benchmark_sets` | the five sets | `set1..3.tsv.gz`, `set4_*`, `set5.tsv.gz`, `pockets.tsv`, `queries.tsv` |

All sets are written in `07_benchmark_sets/` and nowhere else. Stages 1 to 6 only prepare material.

## Data flow

    01 -> 02 -> 03 -> 04 -> 05 -> 06 -> 07

A stage reads final tables and some intermediate tables of earlier stages, never of later ones.
Some stages import code of an earlier stage so that a rule exists once: stages 4 and 5 import stage 2's
`3_pockets_in_structures.py` and `4_conformations.py` (stage 5 also `2_same_protein_structures.py`); stage 5 imports stage 3's `4_sequence_similarity.py` and
`3_ecod_domains.py`. Change a rule in the stage that owns it.
Stage 7 stops if a pair of targets is an active in set 4 and a decoy in sets 1 to 3.

## Running

    pixi install                                   # environment from pixi.lock
    ./rebuild_all.sh v2 v1 v2 v1 v5 v1 v9 19       # one version label per stage, then the number of processes

Also needed: docker (fpocket image pinned by digest in `shared_code/fpocket_local.py`) for stages 1 and 5, and the
program `mmseqs` on the PATH for stage 4. With `cache/` and `structures/` in place a rebuild takes about 35 minutes,
queries no database and reproduces every table byte for byte. Without them the scripts download from the live
services and the result will differ from the published tables.

## Conventions to keep

- **Scripts only.** No hand-picked entry, no manual correction, no override file. A case that a rule cannot decide
  is discarded by a rule, and counted in the log.
- **One pocket definition:** fpocket's explicit pocket of a ligand copy, residues of one chain
  (`shared_code/fpocket_local.py`). TOUGH-M1 (stage 6) keeps the pockets of its authors.
- **Thresholds are named constants** at the top of the script that owns them, and are written to the version record.
- **Deterministic output:** tables are sorted before writing; gzip files are written with mtime 0. A change that is
  not meant to alter results is checked by comparing checksums before and after a rebuild.
- **Reading tables:** residue names and chain names such as `NA` must stay text. Use `common.read_tsv` or
  `keep_default_na=False`.
- **Identifiers:** chains in pocket ids are mmCIF `label_asym_id`; residue lists are author numbers (with insertion
  code). Both chain names are given as columns where it matters.
- **Network results** go through `common.cached()` / `entity_info_cached()` into `cache/<source>/`; nothing is
  downloaded twice. `cache/` layout: `dude`, `chembl`, `wwpdb`, `pdbe`, `rcsb`, `uniprot`, `ecod`, `tough_m1`,
  `fpocket`.
- **New stage or step:** number it so that lexical order is run order, add it to the stage's `run.sh`, its README
  table and its version record; a new stage also goes into `rebuild_all.sh` and the tables of `README.md`.
- **Final tables are read-only** between runs; the runner unlocks and relocks them. Do not edit them by hand.
- When the content of a final table changes, give the stage a new version label and update the numbers in its
  README and in `README.md`.

## Where to look

| Question | File |
|---|---|
| How is a reference pocket chosen? | `01_targets/scripts/4_select_reference.py` (header) |
| When is a pocket of another structure accepted? | `02_same_protein_pockets/scripts/3_pockets_in_structures.py` |
| How are conformational clusters made? | `02_same_protein_pockets/scripts/4_conformations.py` |
| What makes two targets decoys of each other? | `03_target_pairs/scripts/7_target_pairs.py`, `03_target_pairs/README.md` |
| Ligand classes, "same ligand", sites, set-4 decoys | `05_same_ligand_pockets/README.md`, `scripts/1_target_ligands.py`, `scripts/5_sites.py` |
| How is each set assembled, and its columns? | `07_benchmark_sets/scripts/1_write_sets.py`, `07_benchmark_sets/README.md` |
| What exactly was used for a published table? | the stage's `*.VERSION.txt` |
