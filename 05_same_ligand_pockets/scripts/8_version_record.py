"""Same-ligand pockets, step 8: version record. Chooses nothing.

Output: 05_same_ligand_pockets/same_ligand_pockets.VERSION.txt, 05_same_ligand_pockets/structures.sha256.tsv
Usage: .pixi/envs/default/bin/python 05_same_ligand_pockets/scripts/8_version_record.py <version>
"""
import glob
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
import common  # noqa: E402
import pandas as pd  # noqa: E402

HERE = f"{ROOT}/05_same_ligand_pockets"
day = lambda p: time.strftime("%Y-%m-%d", time.gmtime(os.path.getmtime(p)))  # noqa: E731
P = pd.read_csv(f"{HERE}/same_ligand_pockets.tsv", sep="\t", keep_default_na=False)
A = pd.read_csv(f"{HERE}/same_ligand_sites.tsv", sep="\t", keep_default_na=False)
SP = pd.read_csv(f"{HERE}/same_ligand_site_pockets.tsv", sep="\t", keep_default_na=False)
with open(f"{HERE}/structures.sha256.tsv", "w") as f:
    f.write("pdb\tsha256\tbytes\n")
    for pdb in sorted(set(P.pdb) | set(SP.pdb)):
        p = f"{common.STRUCTURES}/{pdb.lower()}.cif.gz"
        f.write(f"{pdb}\t{common.sha256_file(p)}\t{os.path.getsize(p)}\n")
lines = [("version", sys.argv[1]), ("written_utc", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())),
         ("same_ligand_pockets.tsv", f"{len(P)} pockets in {P.pdb.nunique()} entries; {int((P.site != '').sum())} in a site, {int((P.decoy_of != '').sum())} decoy pockets of targets"),
         ("same_ligand_sites.tsv", f"{len(A)} sites on {A.protein.nunique()} proteins, {A.comp.nunique()} ligands"),
         ("same_ligand_site_pockets.tsv", f"{len(SP)} pockets for {SP.site.nunique()} sites on {SP.protein.nunique()} proteins, in {SP.pdb.nunique()} entries")]
for name, f in [("wwPDB chemical component dictionary", "wwpdb/components.cif.gz"), ("PDBe cofactor list", "pdbe/cofactors.json"),
                ("entries per component (RCSB search)", "rcsb/same_ligand_comp_entries.json.gz"), ("ECOD domain list", "ecod/ecod.latest.domains.txt")]:
    lines.append((name, f"cache/{f}, file of {day(f'{common.CACHE}/{f}')}, sha256 {common.sha256_file(f'{common.CACHE}/{f}')}"))
for name in ["01_targets/reference_set", "02_same_protein_pockets/same_protein_pockets", "03_target_pairs/target_pairs"]:
    v = [ln.split(": ", 1)[1].strip() for ln in open(f"{ROOT}/{name}.VERSION.txt") if ln.startswith("version:")][0]
    lines.append((f"made from {name}.tsv", f"version {v}, sha256 {common.sha256_file(f'{ROOT}/{name}.tsv')}"))
for p in ["same_ligand_sites.tsv", "same_ligand_pockets.tsv", "same_ligand_active_sites.tsv", "same_ligand_decoy_targets.tsv", "same_ligand_site_pockets.tsv", "structures.sha256.tsv", "run.sh"] + sorted(os.path.relpath(x, HERE) for x in glob.glob(f"{HERE}/scripts/*.py") + glob.glob(f"{HERE}/intermediate/*.tsv")):
    lines.append((f"05_same_ligand_pockets/{p} sha256", common.sha256_file(f"{HERE}/{p}")))
with open(f"{HERE}/same_ligand_pockets.VERSION.txt", "w") as f:
    f.writelines(f"{k}: {v}\n" for k, v in lines)
print(open(f"{HERE}/same_ligand_pockets.VERSION.txt").read())
