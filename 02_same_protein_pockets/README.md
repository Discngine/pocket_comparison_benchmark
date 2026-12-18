# Stage 2: the pocket of each target in its other structures

**Builds** `same_protein_pockets.tsv` (the actives of sets 1 and 2 come from this table): for every target of `01_targets/reference_set.tsv`, the other
PDB structures of the same protein that hold the reference pocket. No ligand is required in those structures. One row per pocket (PDB entry, chain, pocket residues in author numbering) with its conformational cluster within the target (cut-off 1.0 A) and the cluster representative. `structures.sha256.tsv` lists the structure files used, with checksums.

**Run** (from the repository root): `./02_same_protein_pockets/run.sh <version> [processes]`   (log in `run.log`; about 10 minutes with 19 processes once the structures are downloaded). The outputs are written read-only; `same_protein_pockets.VERSION.txt` records version, time, thresholds, query and download dates, software versions and the checksum of every script, intermediate and output file.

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

| Step | Script (`scripts/`) | What it does | Output (`intermediate/`) | State |
|---|---|---|---|---|
| 1 | `1_reference_pockets.py` | the reference pockets in author, mmCIF and UniProt numbering; selects nothing | `1_reference_pockets.tsv` | run 2026-12-10, reviewed |
| 2 | `2_same_protein_structures.py` | all PDB entities assigned to the target's UniProt accession (RCSB / SIFTS); kept if the entry passes the quality rule and the entity sequence holds every pocket position. No sequence search, no homologues, no ligand required | `2_same_protein_structures.tsv` | run 2026-12-10, reviewed |
| 3 | `3_pockets_in_structures.py` | downloads the entries and reads the pocket residues from the coordinates of every chain; status per chain. Used: `ok` (all pocket residues modelled with all heavy atoms, identical to the reference) and `ok, partial` (identical, but up to 20 % of the pocket residues not modelled and / or side-chain atoms missing; backbone complete, not more than half of the residues without side chain); chooses nothing | `3_pockets_in_structures.tsv`, `3_pocket_ca.npz` | run 2026-12-10, under review |
| 4 | `4_conformations.py` | per entry, one chain per conformation (a further chain is kept only if >= 0.5 A from the chains already kept); conformational clusters per target (mean absolute difference of the pocket CA-CA distance matrices, average linkage), written for cut-offs 0.5 and 1.0 A (both are shown in `docs/conformation_viewer`) | `4_conformations.tsv`, `4_dendrograms.npz` (per target: pockets, distance matrix, linkage tree) | run 2026-12-11 |
| 5 | `5_write_table.py` | writes the final table with the clusters at 1.0 A (chosen 2026-12-11 after inspection in the viewer) and the checksums of the structures; chooses nothing | `../same_protein_pockets.tsv`, `../structures.sha256.tsv` | run 2026-12-11 |
| 6 | `6_version_record.py` | writes the version record; chooses nothing | `../same_protein_pockets.VERSION.txt` | run 2026-12-11 |

Used from outside this folder: `01_targets/reference_set.tsv`, `shared_code/common.py` and `shared_code/fpocket_local.py`
(shared code), `structures/` (mmCIF files), `cache/` (downloads).
