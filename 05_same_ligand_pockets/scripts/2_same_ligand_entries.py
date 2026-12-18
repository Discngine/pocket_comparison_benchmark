"""Same-ligand pockets, step 2: all PDB entries that hold a ligand of a target, or a near-identical one. No structure is read.

Input : 05_same_ligand_pockets/intermediate/1_target_ligands.tsv, 1_components.tsv
        RCSB search: the entries holding a component (kept in cache/rcsb/same_ligand_comp_entries.json.gz)
Output: 05_same_ligand_pockets/intermediate/2_similar_components.tsv   comp (ligand of a target), other_comp, tanimoto
                                                                       (other_comp = comp itself with tanimoto 1, and every
                                                                       drug-like component with Tanimoto >= TANIMOTO)
        05_same_ligand_pockets/intermediate/2_component_entries.tsv    comp, pdb: the entries holding each other_comp

Tanimoto as in 03_target_pairs (shared ligand): Morgan fingerprint, radius 3, 2048 bits, RDKit.
Usage: 2_same_ligand_entries.py [threads]
"""
import gzip
import json
import os
import sys
from multiprocessing.pool import ThreadPool

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
from common import CACHE, RCSB_SEARCH, post_json  # noqa: E402

RDLogger.DisableLog("rdApp.*")
TANIMOTO = 0.9
OUT = f"{ROOT}/05_same_ligand_pockets/intermediate"
STORE = f"{CACHE}/rcsb/same_ligand_comp_entries.json.gz"


def entries_of(comp):
    q = {"query": {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id",
                                                                          "operator": "exact_match", "value": comp}},
         "return_type": "entry", "request_options": {"return_all_hits": True, "results_verbosity": "compact"}}
    return comp, sorted(post_json(RCSB_SEARCH, q).get("result_set", []))


def main():
    C = pd.read_csv(f"{OUT}/1_components.tsv", sep="\t", keep_default_na=False)
    D = C[C.ligand_class == "drug-like"].reset_index(drop=True)
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=3, fpSize=2048)
    fps = [gen.GetFingerprint(Chem.MolFromSmiles(s)) for s in D.smiles]
    ligands = set(pd.read_csv(f"{OUT}/1_target_ligands.tsv", sep="\t", keep_default_na=False).comp)
    rows = []
    for i in [i for i, c in enumerate(D.comp) if c in ligands]:
        sim = np.array(DataStructs.BulkTanimotoSimilarity(fps[i], fps))
        rows += [dict(comp=D.comp[i], other_comp=D.comp[j], tanimoto=1.0 if j == i else round(float(sim[j]), 3)) for j in np.where(sim >= TANIMOTO)[0]]
    S = pd.DataFrame(rows).sort_values(["comp", "other_comp"])
    S.to_csv(f"{OUT}/2_similar_components.tsv", sep="\t", index=False)
    have = json.load(gzip.open(STORE, "rt")) if os.path.exists(STORE) else {}
    todo = sorted(set(S.other_comp) - set(have))
    if todo:
        with ThreadPool(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as tp:
            have.update(dict(tp.imap_unordered(entries_of, todo)))
        os.makedirs(os.path.dirname(STORE), exist_ok=True)
        with gzip.open(STORE + ".tmp", "wt") as f:
            json.dump(have, f)
        os.replace(STORE + ".tmp", STORE)
    E = pd.DataFrame([(c, p) for c in sorted(set(S.other_comp)) for p in have[c]], columns=["comp", "pdb"])
    E.to_csv(f"{OUT}/2_component_entries.tsv", sep="\t", index=False)
    other = S[S.comp != S.other_comp]
    n = E.groupby("comp").size()
    print(f"2_similar_components.tsv: {S.comp.nunique()} ligands of targets; {other.comp.nunique()} have a component with Tanimoto >= {TANIMOTO} "
          f"({len(other)} pairs, {int((other.tanimoto == 1).sum())} with Tanimoto 1.0); {S.other_comp.nunique()} components in all")
    print(f"2_component_entries.tsv: {len(E)} (component, entry) rows, {E.pdb.nunique()} entries; entries per component: median {int(n.median())}, max {n.max()} ({n.idxmax()}); "
          f"components in one entry only: {int((n == 1).sum())}; components without entry: {S.other_comp.nunique() - len(n)}")


if __name__ == "__main__":
    main()
