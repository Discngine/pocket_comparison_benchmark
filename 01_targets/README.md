# Stage 1: the targets and their reference pockets

**Builds** `01_targets/reference_set.tsv`: one row per benchmark target with `accession` (UniProt), `pdb` (reference
structure), `chain` and `residues` (the pocket, author residue numbers). Current version: see `reference_set.VERSION.txt`.

**Run** (from the repository root, needs docker and the pixi environment):

    ./01_targets/run.sh <version> [threads]        e.g. ./01_targets/run.sh v2 12

It runs `scripts/1_...py` to `7_...py` in order, writes the log to `run.log`, intermediate tables to `intermediate/`
and the version record (checksums of inputs, scripts and outputs) to `reference_set.VERSION.txt`.

**Where it sits** (stages run in this order)

    01_targets/                 which proteins, which pocket          -> reference_set.tsv
    02_same_protein_pockets/    the pocket in the target's other      -> same_protein_pockets.tsv
                                structures, conformational clusters
    03_target_pairs/            similar / decoy / excluded for        -> target_pairs.tsv
                                every pair of targets
    04_homolog_pockets/         the pocket in homologous proteins     -> homolog_pockets.tsv
                                outside the target list
    05_same_ligand_pockets/     pockets around the targets' ligands,  -> same_ligand_sites.tsv,
                                and around the same ligands in           same_ligand_pockets.tsv ...
                                unrelated proteins
    06_tough_m1/                the published TOUGH-M1 set            -> tough_m1_pockets.tsv, tough_m1_pairs.tsv.gz
    07_benchmark_sets/          sets 1 to 5: queries, actives,        -> set1, 2, 3, set4_*, set5
                                decoys
    Stages are run in this order; a stage reads tables of the stages before it. See ../README.md.

Stage 2 reads `reference_set.tsv` and, for the annotation of the targets, `intermediate/5_target_list.csv`.

**What is here**

| Path | Content |
|---|---|
| `reference_set.tsv` | the result |
| `reference_set.VERSION.txt`, `run.log` | version record and log of the run that made it |
| `run.sh` | runs the scripts |
| `scripts/1_dude_seeds.py` | DUD-E: entry, ligand, chain, accession of each DUD-E target |
| `scripts/2_chembl_drug_targets.py` | ChEMBL: drug - protein pairs from the drug mechanisms |
| `scripts/3_drug_structures.py` | PDB structures in which such a drug is bound to its protein |
| `scripts/4_select_reference.py` | per protein, the first seed structure that passes all checks |
| `scripts/5_target_list.py` | proteins with a reference and >= 5 entries holding the pocket; orthologue rule |
| `scripts/6_reference_pockets.py` | writes `reference_set.tsv` |
| `scripts/7_version_record.py` | writes the version record and `structures/MANIFEST.tsv` |
| `intermediate/` | tables written by scripts 1-5 (every seed examined, every protein with its reason for exclusion) |

Used from outside this folder: `inputs/dude_targets.tsv` (the 102 DUD-E names), `shared_code/common.py` and
`shared_code/fpocket_local.py` (shared code), `structures/` (mmCIF files), `cache/` (downloads, fpocket results).
All rules and thresholds are stated in the header of each script (`scripts/4_select_reference.py` for the reference pocket).
