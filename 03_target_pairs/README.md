# Stage 3: relation between every pair of targets

**Builds** `target_pairs.tsv`: for every ordered pair of the 204 targets, one label: `similar`, `decoy` or `excluded`, with the reason and the measured values.
Nothing here looks at set-1 pockets; it only uses the targets and their reference pockets.

**Result (v2, 2026-12-18): 14,554 decoy, 1,995 similar and 4,157 excluded pairs.**

**Run** (from the repository root): `./03_target_pairs/run.sh <version> [processes]`   (about 35 minutes on 19 processes, nearly all in step 2)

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

**Definition of a decoy pair**: both pocket domains classified in ECOD, in different X groups ('possible homology', the broadest level); no sequence similarity (E-value > 0.001); no ChEMBL compound in common; no drug-like ligand (at least 20 heavy atoms) bound in the pockets of both targets in the PDB. A pair that is neither similar nor decoy is excluded, with the first reason that applies: same ECOD group but other site (606), sequence-related (7), shared ChEMBL ligand (3,331), shared PDB ligand (10), not in ECOD (203: the pairs of the one target absent from ECOD, which therefore has no decoys).
The ChEMBL test only removes decoys: where a target has no ChEMBL data (5 targets), it removes nothing and the target is kept.

| Step | Script (`scripts/`) | What it does | Output (`intermediate/`) | State |
|---|---|---|---|---|
| 1 | `1_chembl_actives.py` | ChEMBL active compounds of each target (binding assays, pChEMBL >= 5, assay confidence 6-9; in effect single-protein data only) | `1_chembl_actives.tsv`, `1_chembl_targets.tsv` | run 2026-12-16 |
| 2 | `2_shared_ligands.py` | per pair: is there a pair of actives with Tanimoto >= 0.9 (Morgan, radius 3) | `2_shared_ligands.tsv` | run 2026-12-16 (30 min on 19 processes) |
| 3 | `3_ecod_domains.py` | ECOD domain that holds the reference pocket of each target | `3_ecod_domains.tsv` | run 2026-12-17 (ECOD v296 of 2026-12-10, in `cache/ecod/` with its sha256) |
| 4 | `4_sequence_similarity.py` | all-against-all local alignment of the 204 UniProt sequences (Smith-Waterman, E-value for a fixed database size) | `4_sequence_similarity.tsv` | run 2026-12-17 |
| 5 | `5_site_correspondence.py` | for related pairs: do the two reference pockets coincide after superposition | `5_site_correspondence.tsv`, `5_superpositions.npz` | run 2026-12-17; superposition on the residues within 20 A of the pocket; same site = at least 50 % of each pocket within 4 A of the other (threshold chosen 2026-12-17 after inspection in `docs/site_viewer`) |
| 6 | `6_shared_pdb_ligands.py` | per pair: the same drug-like ligand (identical component or Tanimoto >= 0.9; classes in `shared_code/ligand_classes.py`) in contact with a pocket of both targets | `6_target_pdb_ligands.tsv`, `6_shared_pdb_ligands.tsv` | 204 pairs share a PDB ligand; 194 of them were already similar or excluded |
| 7 | `7_target_pairs.py` | combines 2-6 into one label per pair; chooses nothing else | `../target_pairs.tsv` | |
| 8 | `8_version_record.py` | version record | `../target_pairs.VERSION.txt` | |
