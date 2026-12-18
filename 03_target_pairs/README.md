# Stage 3: relation between every pair of targets

**Builds** `target_pairs.tsv`: for every ordered pair of the 204 targets, one label: `similar`, `decoy` or `excluded`, with the reason and the measured values.
Nothing here looks at set-1 pockets; it only uses the targets and their reference pockets.

**State: all steps run one by one (v1, 2026-12-17): 14,767 decoy, 1,995 similar and 3,944 excluded pairs. Logged end-to-end run: `run.log`.**

**Run** (from `benchmark_v2/`): `./03_target_pairs/run.sh <version> [processes]`   (about 35 minutes on 19 processes, nearly all in step 2)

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
    07_benchmark_sets/          sets 1 to 5: queries, actives,        -> set1.tsv.gz ... set5.tsv.gz
                                decoys
    Each stage reads only the final files of the stages before it. See ../README.md.

**Definition of a decoy pair**: different ECOD X group ('possible homology', the broadest level) of the pocket domain, no sequence similarity (E-value > 0.001), no ChEMBL compound in common.
The ChEMBL test only removes decoys: where a target has no ChEMBL data (5 targets), it removes nothing and the target is kept.

| Step | Script (`scripts/`) | What it does | Output (`intermediate/`) | State |
|---|---|---|---|---|
| 1 | `1_chembl_actives.py` | ChEMBL active compounds of each target (binding assays, pChEMBL >= 5, assay confidence 6-9; in effect single-protein data only) | `1_chembl_actives.tsv`, `1_chembl_targets.tsv` | run 2026-12-16 |
| 2 | `2_shared_ligands.py` | per pair: is there a pair of actives with Tanimoto >= 0.9 (Morgan, radius 3) | `2_shared_ligands.tsv` | run 2026-12-16 (30 min on 19 processes) |
| 3 | `3_ecod_domains.py` | ECOD domain that holds the reference pocket of each target | `3_ecod_domains.tsv` | run 2026-12-17 (ECOD v296 of 2026-12-10, in `cache/ecod/` with its sha256) |
| 4 | `4_sequence_similarity.py` | all-against-all local alignment of the 204 UniProt sequences (Smith-Waterman, E-value for a fixed database size) | `4_sequence_similarity.tsv` | run 2026-12-17 |
| 5 | `5_site_correspondence.py` | for related pairs: do the two reference pockets coincide after superposition | `5_site_correspondence.tsv`, `5_superpositions.npz` | run 2026-12-17; superposition on the residues within 20 A of the pocket; same site = at least 50 % of each pocket within 4 A of the other (threshold chosen 2026-12-17 after inspection in `docs/site_viewer`) |
| 6 | `6_target_pairs.py` | combines 2-5 into one label per pair; chooses nothing else | `../target_pairs.tsv` | run 2026-12-17 |
| 7 | `7_version_record.py` | version record | `../target_pairs.VERSION.txt` | run 2026-12-17 |
