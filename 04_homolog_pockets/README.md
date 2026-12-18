# Stage 4: homolog pockets

**Builds** the pockets of homologous proteins that are not targets themselves. They are part of the actives of
set 3 (written by stage 7); sets 1 and 2 do not use them.

A homolog pocket is the reference pocket of a target, carried by a sequence alignment onto a similar protein and
then read in the structures of that protein:

1. sequence search of each target against all PDB chain sequences (MMseqs2, local, E-value <= 1e-30);
2. hits that are another protein outside the 204 targets, with a single UniProt accession, are aligned with the
   target (Smith-Waterman, BLOSUM62); every pocket position must be aligned to a residue;
3. the mapped residues are read in the coordinates, with the rules of stage 2 (at least 80 % modelled, standard
   residues, complete backbone, at most half without full side chain);
4. one chain per conformation of an entry (0.5 A rule of stage 2).

`homolog_pockets.tsv`: 30,305 pockets in 9,708 entries, 1,300 proteins,
for 187 targets. The pocket is not required to be identical to the target's: `pocket_identity` gives the fraction
of identical pocket residues (1,006 identical; 1,290 at 0.9-1; 4,513 at 0.7-0.9; 13,781 at 0.5-0.7; 9,715 below),
so the set can be restricted afterwards.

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

**Run** (from the repository root): `./04_homolog_pockets/run.sh <version> [processes]`   (needs `mmseqs` on the PATH;
about 1 minute once the structures are downloaded, about 15 minutes with the download; log in `run.log`)

| File | Content |
|---|---|
| `homolog_pockets.tsv` | one row per pocket = (`target`, `pocket`): `protein` (UniProt accession of the homolog), `pdb`, `label_chain`, `auth_chain`, `residues` (author numbering, order of the target's reference pocket, `-` = not modelled), `mapped_pocket`, `pocket_identity`, `seq_identity`, `evalue`, `complete`. The same chain can be a pocket for several targets, with other residues. |
| `structures.sha256.tsv` | checksums of the structure files used |
| `homolog_pockets.VERSION.txt` | version, time, MMseqs2 version, checksum of the sequence file, checksums of inputs, scripts and outputs |

| Step | Script (`scripts/`) | What it does | Result (v1) |
|---|---|---|---|
| 1 | `1_sequence_search.py` | local MMseqs2 search of the target segments against `cache/wwpdb/pdb_seqres.txt.gz` | 130,119 (target, entity) hits |
| 2 | `2_homolog_entities.py` | sorts the hits, maps the pocket | other target 62,117; **usable 30,739**; same protein 16,092; pocket not covered 14,117; quality 3,867; protein not unique 3,187 |
| 3 | `3_pockets_in_structures.py` | the mapped pocket in the coordinates (code of stage 2) | 48,646 chains, 46,528 used |
| 4 | `4_homolog_pockets.py` | one chain per conformation of an entry | 30,305 pockets |
| 5 | `5_version_record.py` | version record | |

Not included: structures of the targets themselves with a changed pocket residue (mutants), and hits that are
other targets (they are in set 3 with their own reference pocket). The RCSB web search is not used: it returns at
most 2,000 hits per query and missed about 12,000 target-entry pairs that the local search finds.
