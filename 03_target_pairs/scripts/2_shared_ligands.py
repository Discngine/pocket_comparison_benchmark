"""Target pairs, step 2: do two targets share a ligand? Chooses nothing else.

Input : 03_target_pairs/intermediate/1_chembl_actives.tsv, 01_targets/reference_set.tsv
Output: 03_target_pairs/intermediate/2_shared_ligands.tsv, one row per unordered pair of targets (a < b):
          a, b                  UniProt accessions
          n_a, n_b              active compounds of each (0: no ChEMBL data, the test cannot link the pair)
          n_identical           compounds (ChEMBL id) active on both
          max_tanimoto          highest Tanimoto similarity between an active of a and an active of b
          mol_a, mol_b          the compound pair that gives it (first in ChEMBL id order when tied)
          shared_ligand         True if max_tanimoto >= TANIMOTO

Fingerprints as in the original benchmark (clusters/04_defineDecoySets.py): Morgan, radius 3, 2048 bits (RDKit).
Compounds whose SMILES RDKit cannot read are left out (counted in the log).
Usage: 2_shared_ligands.py [processes]
"""
import itertools
import os
import sys
from multiprocessing import Pool

import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
from common import read_tsv  # noqa: E402

TANIMOTO = 0.9
RADIUS, BITS = 3, 2048
OUT = f"{ROOT}/03_target_pairs/intermediate"
FPS = {}          # accession -> (compound ids, fingerprints), filled before the worker processes are started


def pair(ab):
    a, b = ab
    (ia, fa), (ib, fb) = FPS.get(a, ([], [])), FPS.get(b, ([], []))
    row = dict(a=a, b=b, n_a=len(ia), n_b=len(ib), n_identical=len(set(ia) & set(ib)), max_tanimoto="", mol_a="", mol_b="")
    best = (-1.0, "", "")
    for i, f in zip(ia, fa) if len(ia) <= len(ib) else zip(ib, fb):       # loop over the smaller list
        other_ids, other = (ib, fb) if len(ia) <= len(ib) else (ia, fa)
        s = DataStructs.BulkTanimotoSimilarity(f, other)
        m = max(s)
        if m > best[0]:
            j = other_ids[s.index(m)]
            best = (m, i, j) if len(ia) <= len(ib) else (m, j, i)
    if best[0] >= 0:
        row.update(max_tanimoto=round(best[0], 4), mol_a=best[1], mol_b=best[2])
    row["shared_ligand"] = best[0] >= TANIMOTO
    return row


def main():
    RDLogger.DisableLog("rdApp.*")
    A = pd.read_csv(f"{OUT}/1_chembl_actives.tsv", sep="\t")
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=BITS)
    fp, bad = {}, 0
    for cid, smi in A.drop_duplicates("molecule_chembl_id")[["molecule_chembl_id", "smiles"]].itertuples(index=False):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            bad += 1
        else:
            fp[cid] = gen.GetFingerprint(mol)
    for acc, g in A.groupby("accession"):
        ids = sorted(c for c in g.molecule_chembl_id if c in fp)
        FPS[acc] = (ids, [fp[c] for c in ids])
    accs = sorted(read_tsv(f"{ROOT}/01_targets/reference_set.tsv").accession.unique())
    pairs = list(itertools.combinations(accs, 2))
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 8) as pool:
        rows = pool.map(pair, pairs, chunksize=20)
    D = pd.DataFrame(rows)
    D.to_csv(f"{OUT}/2_shared_ligands.tsv", sep="\t", index=False)
    t = pd.to_numeric(D.max_tanimoto)
    print(f"fingerprints: {len(fp)} compounds; SMILES not read by RDKit: {bad}")
    print(f"2_shared_ligands.tsv: {len(D)} pairs of {len(accs)} targets; without data on one side: {int(((D.n_a == 0) | (D.n_b == 0)).sum())}")
    print(f"  shared ligand (Tanimoto >= {TANIMOTO}): {int(D.shared_ligand.sum())} pairs, of which with an identical compound: {int((D.n_identical > 0).sum())}")
    print(f"  max Tanimoto of the other pairs: 0.8-0.9: {int(((t >= 0.8) & (t < 0.9)).sum())}, 0.7-0.8: {int(((t >= 0.7) & (t < 0.8)).sum())}, below 0.7: {int((t < 0.7).sum())}")


if __name__ == "__main__":
    main()
