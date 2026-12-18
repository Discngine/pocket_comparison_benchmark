"""Candidate targets, step 1: drug - target pairs from the ChEMBL drug mechanism table.

Output: 01_targets/intermediate/2_drug_target_pairs.tsv   one row per (drug parent molecule, UniProt accession)
Kept  : small molecules with a structure; mechanism with direct interaction; target of type SINGLE PROTEIN
        (complexes and protein families do not say which chain the drug binds). All clinical phases are kept, the
        phase is a column. Counts of what is left out are printed.
An accession that is no longer a current UniProt entry is replaced by the entries that list it as secondary accession
(as in the DUD-E track); the accession ChEMBL gives is kept in column chembl_accession.
Network results are cached in cache/chembl/drug_mechanisms/.
"""
import gzip
import json
import os
import sys
import time

import pandas as pd
import requests

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
from common import current_accessions  # noqa: E402
CACHE = f"{ROOT}/cache/chembl/drug_mechanisms"
OUT = f"{ROOT}/01_targets/intermediate"
API = "https://www.ebi.ac.uk/chembl/api/data"


def get(url, params):
    for attempt in range(25):
        try:
            r = requests.get(url, params=params, timeout=120, headers={"Accept": "application/json"})
            r.raise_for_status()
            return r.json()
        except (requests.RequestException, json.JSONDecodeError):
            time.sleep(min(30, 3 * (attempt + 1)))
    raise RuntimeError(url)


def cached(name, fn):
    p = f"{CACHE}/{name}.json.gz"
    if os.path.exists(p):
        return json.load(gzip.open(p, "rt"))
    v = fn()
    with gzip.open(p + ".tmp", "wt") as f:
        json.dump(v, f)
    os.replace(p + ".tmp", p)
    return v


def all_pages(resource, key, **params):
    out, offset = [], 0
    while True:
        d = get(f"{API}/{resource}.json", dict(params, limit=1000, offset=offset))
        out += d[key]
        if not d["page_meta"]["next"]:
            return out
        offset += 1000


def by_ids(resource, key, field, ids, chunk=40):
    out = []
    ids = sorted(set(ids))
    for i in range(0, len(ids), chunk):
        d = get(f"{API}/{resource}.json", {f"{field}__in": ",".join(ids[i:i + chunk]), "limit": 1000})
        out += d[key]
    return out


def main():
    mech = cached("mechanisms", lambda: all_pages("mechanism", "mechanisms"))
    status = cached("status", lambda: get(f"{API}/status.json", {}))
    print("ChEMBL release:", status.get("chembl_db_version"), status.get("chembl_release_date"), "| mechanisms:", len(mech))
    targets = {t["target_chembl_id"]: t for t in cached("targets", lambda: by_ids("target", "targets", "target_chembl_id", [m["target_chembl_id"] for m in mech if m["target_chembl_id"]]))}
    mols = {m["molecule_chembl_id"]: m for m in cached("molecules", lambda: by_ids("molecule", "molecules", "molecule_chembl_id", [m["molecule_chembl_id"] for m in mech] + [m["parent_molecule_chembl_id"] for m in mech if m.get("parent_molecule_chembl_id")]))}
    rows, drop = [], {}

    def no(reason):
        drop[reason] = drop.get(reason, 0) + 1

    for m in mech:
        mol = mols.get(m.get("parent_molecule_chembl_id") or "") or mols.get(m["molecule_chembl_id"])
        if mol is None:
            no("molecule record missing"); continue
        if mol.get("molecule_type") != "Small molecule":
            no("not a small molecule (%s)" % mol.get("molecule_type")); continue
        ik = (mol.get("molecule_structures") or {}).get("standard_inchi_key")
        if not ik:
            no("small molecule without structure"); continue
        t = targets.get(m["target_chembl_id"] or "")
        if t is None:
            no("no target"); continue
        if t["target_type"] != "SINGLE PROTEIN":
            no("target type " + t["target_type"]); continue
        if not m.get("direct_interaction"):
            no("no direct interaction"); continue
        acc = [c["accession"] for c in t["target_components"] if c.get("accession")]
        if len(acc) != 1:
            no("single protein without one accession"); continue
        cur = current_accessions(acc[0])
        if not cur:
            no("accession obsolete in UniProt, no successor"); continue
        for a in cur:
            rows.append(dict(accession=a, chembl_accession=acc[0], target_chembl_id=t["target_chembl_id"], target_name=t["pref_name"], organism=t["organism"],
                             drug_chembl_id=mol["molecule_chembl_id"], drug_name=mol.get("pref_name") or "", inchikey=ik,
                             smiles=(mol.get("molecule_structures") or {}).get("canonical_smiles"),
                             max_phase=float(m.get("max_phase") or mol.get("max_phase") or 0), action_type=m.get("action_type") or "",
                             mechanism=m.get("mechanism_of_action") or "", site_id=m.get("site_id"), binding_site_comment=m.get("binding_site_comment") or "",
                             mec_id=m["mec_id"]))
    df = pd.DataFrame(rows).sort_values(["accession", "max_phase", "drug_chembl_id"], ascending=[True, False, True])
    df = df.drop_duplicates(["accession", "drug_chembl_id"])
    df.to_csv(f"{OUT}/2_drug_target_pairs.tsv", sep="\t", index=False)
    print("left out:"); [print(f"  {v:6d}  {k}") for k, v in sorted(drop.items(), key=lambda x: -x[1])]
    moved = df[df.accession != df.chembl_accession]
    print("pairs whose ChEMBL accession was replaced by its UniProt successor:", len(moved), sorted(set(moved.chembl_accession + ">" + moved.accession)))
    print(f"kept: {len(df)} drug-target pairs, {df.accession.nunique()} proteins, {df.drug_chembl_id.nunique()} drugs")
    print("pairs by phase:", df.max_phase.value_counts().sort_index().to_dict())
    print("proteins with an approved drug (phase 4):", df[df.max_phase == 4].accession.nunique())
    print("action types:", df.action_type.value_counts().head(12).to_dict())


if __name__ == "__main__":
    main()
