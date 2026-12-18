# Stage 6: TOUGH-M1

**Builds** set 5 material: the published TOUGH-M1 data set (Govindaraj & Brylinski, BMC Bioinformatics 19:91, 2018;
data doi:10.7910/DVN/L7H7JJ, CC0) in the file formats of this benchmark. Nothing is added or dropped: 7,524 pockets,
1,061,926 pairs (505,116 active: ligand Tanimoto >= 0.7; 556,810 decoy: < 0.2), in the listed orientation.
It does not use the 204 targets or any other stage.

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

**Run** (from the repository root): `./06_tough_m1/run.sh <version> [processes]`   (about 2 minutes; the published files,
0.8 GB, are downloaded into `cache/tough_m1/` if absent; log in `run.log`)

| File | Content |
|---|---|
| `tough_m1_pockets.tsv` | `pocket` (name `t000` ... in the order of the published list), `code5` (TOUGH-M1 id: PDB id + chain), `fpocket_pocket`, `n_residues`, `residues` (numbers in the structure file), `pocket_seq`, `ligand_smiles` |
| `tough_m1_pairs.tsv.gz` | `query`, `pocket`, `label` (`active` / `decoy`), and the three numbers of the published lists |
| `../structures_tough_m1/<name>.cif.gz` | one mmCIF per entry: the TOUGH-M1 protein chain and its ligand |
| `structures.sha256.tsv`, `tough_m1.VERSION.txt` | checksums; version, source, checksums of the published files |

Pocket of an entry: the fpocket pocket named in the published list; its residues are those lining the alpha spheres
of that pocket. They equal the residue list carried by the published fpocket file for 7,372 of 7,524 pockets (98.0 %;
minimum overlap 0.83, see `intermediate/1_pocket_check.tsv`). Median 23 residues (5 to 107).
