# Stage 5: same-ligand pockets

**Builds** the material of set 4, "the same drug-like ligand in an unrelated protein".

- A **ligand pocket** is the pocket definition of the benchmark (stage 1) applied to one copy of a ligand: fpocket's
  explicit pocket of that copy, its residues on one protein chain.
- A **site** is one location of a ligand on one protein: its ligand pockets that overlap by at least half.
- Two sites are each other's **actives** if they hold the same ligand (identical, or Tanimoto >= 0.9) on unrelated
  proteins (other ECOD X group, no sequence similarity: the rules of the decoys).
- A site is also taken in the **other structures of its protein**, whatever is bound there ("same site" pockets).
- The **decoy targets** of a site are the targets unrelated to its protein that do not hold the ligand; their decoy
  pockets are their ligand pockets.
The ligands are the drug-like ligands found in the pockets of the 204 targets; the sites are taken anywhere in the PDB.

Result (v4): 2,258 sites on 1,320 proteins (508 sites on 123 targets), 386 ligands; 6,461 ligand-bound pockets and
230,468 same-site pockets (36,815 entries); 15,563 pairs of active sites; 9,126 decoy pockets of targets.
Residues per ligand pocket: median 27 (in the sites of the set: 21; decoy pockets: 28).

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

**Run** (from `benchmark_v2/`): `./05_same_ligand_pockets/run.sh <version> [processes]`   (about 50 minutes on 19
processes, of which 25 for about 24,000 fpocket runs; needs docker; log in `run.log`)

| File | Content |
|---|---|
| `same_ligand_sites.tsv` | `site` (the ligand pocket that defines it), `protein`, `comp`, `target` (accession if the protein is a target), `ecod_X`, `n_ligand_bound`, `n_active_sites`, `n_decoy_targets` |
| `same_ligand_pockets.tsv` | every ligand pocket used: `pocket` (`<pdb>_<protein chain>_<ligand chain>`, mmCIF label_asym_id), `site` (if in a site of the set), `decoy_of` (accession if it is a decoy pocket of that target), `pdb`, `comp`, `ligand_chain`, `label_chain`, `auth_chain`, `residues` (author numbering), `n_residues`, `complete` |
| `same_ligand_site_pockets.tsv` | a site in another structure of its protein: `pocket` (`<pdb>_<chain>@<site>`), `site`, `protein`, `pdb`, `label_chain`, `auth_chain`, `residues` (order of the site, `-` = not modelled), `complete` |
| `same_ligand_active_sites.tsv` | `site`, `active_site`, `tanimoto` (both directions) |
| `same_ligand_decoy_targets.tsv` | `site`, `decoy_target` |
| `structures.sha256.tsv`, `same_ligand_pockets.VERSION.txt` | checksums of the structure files (in `../structures/`); version, dated inputs, checksums |

| Step | Script (`scripts/`) | What it does | Result (v3) |
|---|---|---|---|
| 1 | `1_target_ligands.py` | class of every PDB component; the drug-like ligands in the targets' pockets | 8,014 drug-like ligands of targets |
| 2 | `2_same_ligand_entries.py` | components with Tanimoto >= 0.9 (Morgan radius 3, 2048 bits); all PDB entries holding them | 15,595 entries |
| 3 | `3_ligand_pockets.py` | the fpocket pocket of every ligand copy (results kept in `cache/fpocket/`) | 26,259 copies; 21,195 usable (interface 2,478; covalent 1,544; quality 334; ligand incomplete 329; modified residue 116; small pocket 88; no fpocket pocket 87; other 88) |
| 4 | `4_pocket_proteins.py` | protein, ECOD group and target of each ligand pocket | |
| 5 | `5_sites.py` | sites; pairs of sites with the same ligand on different proteins: same ECOD group 16,923; **unrelated 15,563**; not in ECOD 4,624; sequence related 149; decoy targets per site | 10,792 sites, 2,258 in the set |
| 6 | `6_site_structures.py` | the other PDB entities of each site's protein; site mapped by alignment, identical residues required | 38,400 entries |
| 7 | `7_site_pockets.py` | the sites in the coordinates (rules and code of stage 2), one chain per conformation of an entry | 324,225 chains; **230,468 pockets** (repeats 83,201; ligand-bound pocket of the site 5,714; not modelled 2,475; other 2,367) |
| 8 | `8_version_record.py` | version record | |

Rules of a ligand pocket (step 3): entry X-ray / EM / neutron at <= 3.5 A; ligand not on fpocket's list of groups
kept as part of the protein; at least 80 % of the ligand's heavy atoms modelled; ligand not covalently bound; the
chain holds at least 75 % of the protein residues within 4.5 A of the ligand (other chains and symmetry mates
counted) and of the polymer residues of the fpocket pocket; at least 10 residues, all standard, complete backbone, at
most half without full side chain. A decoy pocket of a target must have at least half of its residues in the
target's benchmark pocket.

Drug-like means: a non-polymer component with at least 10 heavy atoms that is not an additive (ions, solvents,
buffers, detergents, lipids), not a cofactor (PDBe cofactor list, hemes, flavins, folates and a few more), not a
nucleoside or nucleotide, and not lipid-like. Small metabolites and dyes are therefore included; the ligands with
most sites are AKG (184), OGA (55), SAL (37), MTX (35).
