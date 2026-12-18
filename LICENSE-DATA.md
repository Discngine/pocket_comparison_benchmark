# Licence of the data

The data tables of this repository (every `.tsv`, `.tsv.gz` and `.VERSION.txt` file in the stage folders `01_targets/`
to `07_benchmark_sets/`, and `inputs/dude_targets.tsv`) are made available under the
**Creative Commons Attribution-ShareAlike 4.0 International licence (CC BY-SA 4.0)**,
https://creativecommons.org/licenses/by-sa/4.0/ .

Why share-alike: the list of targets, the relations between targets and therefore the decoys of every set are derived
in part from ChEMBL, which is distributed under CC BY-SA 3.0 Unported. Adaptations of ChEMBL data have to be
distributed under the same licence or a later version of it.

When you use the data, cite this benchmark and the sources it is built from (table "Sources and licences" in
`README.md`); name ChEMBL with its release.

Parts with wider terms at their origin:
- `06_tough_m1/` and `07_benchmark_sets/set5.tsv.gz` are a conversion of TOUGH-M1 (Govindaraj and Brylinski 2018),
  published under CC0 1.0. They contain nothing from ChEMBL.
- Protein structures (wwPDB) are CC0 1.0; they are not part of this repository.

This licence covers the data only. The scripts are under the MIT licence (`LICENSE`).
