"""Target pairs, step 1: the ChEMBL active compounds of each target. Chooses nothing about pairs.

Input : 01_targets/reference_set.tsv (the accessions), ChEMBL web service (downloads kept in cache/chembl/actives/)
Output: 03_target_pairs/intermediate/1_chembl_targets.tsv, one row per ChEMBL target of an accession:
          accession, target_chembl_id, target_type, pref_name
          assays         binding assays of that ChEMBL target with confidence score in CONFIDENCE
          activities     activities passing the filters below, before the confidence score is applied
          used           of those, activities measured in one of the assays above
        03_target_pairs/intermediate/1_chembl_actives.tsv, one row per (accession, compound):
          accession, molecule_chembl_id, smiles, max_pchembl, n_activities

Filters, as in the original benchmark (clusters/03_getChemblCompounds.py):
  ChEMBL targets that contain the accession, of type SINGLE PROTEIN, PROTEIN FAMILY or SELECTIVITY GROUP;
  binding assays (assay_type B); activity type in TYPES; relation '='; pChEMBL >= 5 (10 uM or better);
  assay confidence score 6-9. The original passed the confidence score to the activity query, where the service
  ignores it; here it is applied through the assay list.
Compounds without a SMILES in ChEMBL are left out (counted in the log).
"""
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
from common import cached, get_retry, read_tsv  # noqa: E402

API = "https://www.ebi.ac.uk/chembl/api/data"
TARGET_TYPES = ("SINGLE PROTEIN", "PROTEIN FAMILY", "SELECTIVITY GROUP")
TYPES = ("IC50", "Kd", "Ki", "Potency", "XC50", "EC50", "AC50")
CONFIDENCE = (6, 7, 8, 9)
PCHEMBL = 5
OUT = f"{ROOT}/03_target_pairs/intermediate"


def pages(resource, key, params):
    """All records of a query (the service returns at most 1000 per page)."""
    out, offset = [], 0
    while True:
        d = get_retry(f"{API}/{resource}.json", dict(params, limit=1000, offset=offset), timeout=180).json()
        out += d[key]
        offset += 1000
        if offset >= d["page_meta"]["total_count"]:
            assert len(out) == d["page_meta"]["total_count"], (resource, params, len(out), d["page_meta"]["total_count"])
            return out


def chembl_targets(acc):
    return cached(f"chembl/actives/targets/{acc}", lambda: [
        {k: t[k] for k in ("target_chembl_id", "target_type", "pref_name")}
        for t in pages("target", "targets", {"target_components__accession": acc, "target_type__in": ",".join(TARGET_TYPES)})])


def assays(tid):
    return cached(f"chembl/actives/assays/{tid}", lambda: sorted(
        a["assay_chembl_id"] for a in pages("assay", "assays", {"target_chembl_id": tid, "assay_type": "B", "only": "assay_chembl_id,confidence_score",
                                                                 "confidence_score__in": ",".join(map(str, CONFIDENCE))})))


def activities(tid):
    return cached(f"chembl/actives/activities/{tid}", lambda: [
        [a["molecule_chembl_id"], a["canonical_smiles"], a["assay_chembl_id"], float(a["pchembl_value"])]
        for a in pages("activity", "activities", {"target_chembl_id": tid, "assay_type": "B", "standard_relation": "=", "pchembl_value__gte": PCHEMBL,
                                                  "standard_type__in": ",".join(TYPES), "only": "molecule_chembl_id,canonical_smiles,assay_chembl_id,pchembl_value"})])


def one(acc):
    trows, crows = [], []
    for t in sorted(chembl_targets(acc), key=lambda t: t["target_chembl_id"]):
        ok, act = set(assays(t["target_chembl_id"])), activities(t["target_chembl_id"])
        used = [a for a in act if a[2] in ok]
        trows.append(dict(accession=acc, **t, assays=len(ok), activities=len(act), used=len(used)))
        crows += [(acc, a[0], a[1], a[3]) for a in used]
    return trows, crows


def main():
    accs = sorted(read_tsv(f"{ROOT}/01_targets/reference_set.tsv").accession.unique())
    with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as ex:
        res = list(ex.map(one, accs))
    T = pd.DataFrame([r for t, _ in res for r in t])
    C = pd.DataFrame([r for _, c in res for r in c], columns=["accession", "molecule_chembl_id", "smiles", "pchembl"])
    no_smiles = C[C.smiles.isna()].molecule_chembl_id.nunique()
    C = C.dropna(subset=["smiles"])
    A = C.groupby(["accession", "molecule_chembl_id"], as_index=False).agg(smiles=("smiles", "first"), max_pchembl=("pchembl", "max"), n_activities=("pchembl", "size"))
    assert (C.groupby("molecule_chembl_id").smiles.nunique() == 1).all(), "a compound with two SMILES"
    os.makedirs(OUT, exist_ok=True)
    T.to_csv(f"{OUT}/1_chembl_targets.tsv", sep="\t", index=False)
    A.sort_values(["accession", "molecule_chembl_id"]).to_csv(f"{OUT}/1_chembl_actives.tsv", sep="\t", index=False)
    n = A.groupby("accession").size().reindex(accs, fill_value=0)
    print(f"1_chembl_targets.tsv: {len(T)} ChEMBL targets for {T.accession.nunique()} of {len(accs)} accessions; by type {T.target_type.value_counts().to_dict()}")
    print(f"  activities passing the filters {int(T.activities.sum())}, of which in an assay with confidence {CONFIDENCE[0]}-{CONFIDENCE[-1]}: {int(T.used.sum())}")
    print(f"1_chembl_actives.tsv: {len(A)} (accession, compound) rows, {A.molecule_chembl_id.nunique()} compounds; compounds without SMILES left out: {no_smiles}")
    print(f"  actives per target: min {n.min()}, median {int(n.median())}, max {n.max()}; targets without actives ({int((n == 0).sum())}): {' '.join(n[n == 0].index)}")


if __name__ == "__main__":
    main()
