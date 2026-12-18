# Stage 7: the benchmark sets

**Builds** the five sets. A set is a list of comparisons: a query pocket against its actives and its decoys.

| Set | Actives of a query pocket | Queries | Comparisons (active + decoy) |
|---|---|---|---|
| 1 | the other pockets of its conformational cluster (same protein) | 298 of 203 targets | 12,862 + 2,783,159 |
| 2 | the pockets of the same protein in its other conformational clusters | 238 of 82 targets | 15,468 + 2,261,045 |
| 3 | all pockets of the other targets that are similar to its target (same ECOD group, same site; 370,551) and the pockets of homologous proteins outside the target list (stage 4; 53,315) | 352 of 199 targets | 423,866 + 3,272,698 |
| 4 | same drug-like ligand in an unrelated protein (stage 5); written per site, see below | 6,461 ligand-bound pockets of 2,258 sites | 3.31 million + 52.7 million (0.42 + 8.04 million for the queries on targets) |
| 5 | TOUGH-M1 as published (stage 6) | 6,954 | 505,116 + 556,810 |

In sets 1 to 3 the queries are the representative pockets of the 360 conformational clusters and the decoys are the same: all
pockets of the decoy targets of the query's protein (median 9,784 per query). A query without any active in a set is
not part of that set. Pockets of excluded targets are never compared with the query.

Set 4 is symmetric. A query is a pocket that holds the ligand; its actives are all pockets of the sites that hold
the same ligand on unrelated proteins: their ligand-bound pockets (which are queries themselves) and the same sites
in the other structures of those proteins, whatever is bound there. All queries of a site share their actives and
decoys, so the set is written per site: the comparisons of a query are the rows of its site in
`set4_actives.tsv.gz` and `set4_decoys.tsv.gz`. Filters: `representative` (one query per site), `on_target` (sites
on the 204 targets) in `set4_queries.tsv`; `kind` (`ligand bound` / `same site`) in `set4_actives.tsv.gz`.
Set 5 is the published pair list, unchanged.

**Run** (from `benchmark_v2/`): `./07_benchmark_sets/run.sh <version>`   (about 1 minute; log in `run.log`)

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

| File | Content |
|---|---|
| `pockets.tsv` | every pocket once (13,222): `pocket` (id, `<pdb>_<label_chain>`), `target`, `pdb`, `label_chain`, `auth_chain`, `residues` (author numbering, `-` = not modelled), `complete`, `cluster`, `representative` |
| `queries.tsv` | the 360 queries: `query`, `target`, `cluster`, `cluster_size`, `complete`, number of actives in each set (`set3_from_homologs`: the part of `set3_actives` that are homolog pockets), number of decoys |
| `set3.tsv.gz` | as sets 1 and 2, with a column `source` for the actives: `similar target` (a pocket of another target, in `pockets.tsv`) or `homolog` (its residues are in `../04_homolog_pockets/homolog_pockets.tsv` under the query's target and the pocket id) |
| `set1.tsv.gz`, `set2.tsv.gz` | one row per comparison: `query`, `pocket`, `label` (`active` or `decoy`) |
| `set4_queries.tsv` | `query`, `site`, `representative`, `on_target` |
| `set4_actives.tsv.gz` | `site`, `pocket`, `kind`: the actives of every query of that site |
| `set4_decoys.tsv.gz` | `site`, `pocket`: the decoys of every query of that site. Residues of the pockets of set 4: `../05_same_ligand_pockets/same_ligand_pockets.tsv` (ids `<pdb>_<protein chain>_<ligand chain>`) and `same_ligand_site_pockets.tsv` (ids `<pdb>_<chain>@<site>`) |
| `set5.tsv.gz` | `query`, `pocket`, `label`; pocket names `t000` ..., residues in `../06_tough_m1/tough_m1_pockets.tsv`, structures in `../structures_tough_m1/` |
| `benchmark_sets.VERSION.txt` | version, time, versions and checksums of the tables it was made from, checksums of the outputs |

| Step | Script (`scripts/`) | What it does |
|---|---|---|
| 1 | `1_write_sets.py` | writes `pockets.tsv`, `queries.tsv` and the five sets from the final tables of stages 2 to 6; measures and chooses nothing |
| 2 | `2_version_record.py` | writes the version record |

The structure files of the pockets are in `../structures/<pdb>.cif.gz`; their checksums in
`../02_same_protein_pockets/structures.sha256.tsv`.
