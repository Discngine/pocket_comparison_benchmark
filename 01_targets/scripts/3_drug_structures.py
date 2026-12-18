"""Candidate targets, step 2: crystal evidence that the drug binds the target, and where.

usage: 3_drug_structures.py [processes]
Input : 01_targets/intermediate/2_drug_target_pairs.tsv, cache/wwpdb/comp_inchikey.json.gz (from the wwPDB component dictionary)
Output: 01_targets/intermediate/3_drug_structures.tsv  every copy of a drug found in a structure of its target, with its contacts
        01_targets/intermediate/3_drug_target_pairs_with_structures.tsv      c1 pairs with the evidence summary (n entries, best instance)

Evidence = the drug itself (PDB chemical component with the same standard InChIKey as the ChEMBL parent molecule;
tier "exact"; or same connectivity layer only, tier "connectivity": other stereo / charge / isotope annotation) is a
non-polymer ligand in a PDB entry, in contact (heavy atoms within 4.5 A) with >= 5 residues of a chain that RCSB/SIFTS
maps to the UniProt accession of the ChEMBL mechanism target.
"""
import gzip
import json
import os
import sys
from multiprocessing import Pool

import gemmi
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "shared_code"))   # shared code
from common import CONTACT, RCSB_SEARCH, ROOT, cached, cif_path, component_inchikeys, entity_info_cached, post_json, read_tsv  # noqa: E402

OUT = f"{ROOT}/01_targets/intermediate"
MIN_CONTACT = 5


def search(nodes, return_type):
    q = {"query": {"type": "group", "logical_operator": "and", "nodes": nodes}, "return_type": return_type,
         "request_options": {"return_all_hits": True, "results_verbosity": "compact"}}
    return post_json(RCSB_SEARCH, q).get("result_set", [])


def term(attr, value):
    return {"type": "terminal", "service": "text", "parameters": {"attribute": attr, "operator": "exact_match", "value": value}}


def own_entities(acc):
    """Polymer entities ('1ABC_1') that RCSB maps to a UniProt accession."""
    a = "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers"
    return cached(f"rcsb/entities_of_accession/{acc}", lambda: search([term(a + ".database_accession", acc), term(a + ".database_name", "UniProt")], "polymer_entity"))


def comp_entries(comp):
    return cached(f"rcsb/entries_of_component/{comp}", lambda: search([term("rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id", comp)], "entry"))


def process(job):
    pdb, wanted = job      # wanted: list of (accession, comp, [label asym ids of the target entity])
    out = []
    try:
        p = cif_path(pdb)
        if p is None:
            return [dict(pdb=pdb, accession=a, comp=c, fail="no structure file") for a, c, _ in wanted]
        st = gemmi.make_structure_from_block(gemmi.cif.read(p)[0])
        st.setup_entities()
        st.remove_hydrogens()
        model = st[0]
        poly = []          # (label asym, auth chain, residue, atoms)
        for ch in model:
            for res in ch.get_polymer():
                xyz = np.array([a.pos.tolist() for a in res])
                if len(xyz):
                    poly.append((res.subchain, ch.name, res, xyz))
        cen = np.array([x[3].mean(0) for x in poly])
        for acc, comp, asyms in wanted:
            asyms = set(asyms)
            n_inst = 0
            for ch in model:
                for res in ch:
                    if res.name != comp or res.het_flag != "H":
                        continue
                    la = np.array([a.pos.tolist() for a in res])
                    if len(la) < 6:
                        continue
                    n_inst += 1
                    near = np.where(np.sqrt(((cen - la.mean(0)) ** 2).sum(1)) < 12 + np.sqrt(((la - la.mean(0)) ** 2).sum(1)).max())[0]
                    by = {}
                    for i in near:
                        sub, auth, r, xyz = poly[i]
                        if np.sqrt(((xyz[:, None, :] - la[None, :, :]) ** 2).sum(-1)).min() <= CONTACT:
                            by.setdefault(sub, []).append((auth, r.label_seq, f"{r.seqid.num}{r.seqid.icode.strip()}", r.name))
                    tgt = {s: v for s, v in by.items() if s in asyms}
                    if not tgt:
                        continue
                    best = max(tgt, key=lambda s: len(tgt[s]))
                    n_t = len(tgt[best])
                    n_o = sum(len(v) for s, v in by.items() if s != best)
                    occ = float(np.mean([a.occ for a in res]))
                    out.append(dict(pdb=pdb, accession=acc, comp=comp, ligand=f"{comp}:{ch.name}:{res.seqid.num}", lig_atoms=len(la), occupancy=round(occ, 2),
                                    label_chain=best, auth_chain=tgt[best][0][0], n_contact_target=n_t, n_contact_other=n_o,
                                    interface_frac=round(n_o / (n_o + n_t), 2), label_seq=json.dumps([x[1] for x in tgt[best]]),
                                    auth_res=json.dumps([x[2] for x in tgt[best]]), fail=""))
            if n_inst == 0:
                out.append(dict(pdb=pdb, accession=acc, comp=comp, fail="component not found as non-polymer residue"))
    except Exception as e:  # noqa: BLE001
        out.append(dict(pdb=pdb, accession="", comp="", fail=f"error: {type(e).__name__}: {e}"))
    return out


def main():
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    pairs = read_tsv(f"{OUT}/2_drug_target_pairs.tsv", text=("accession", "chembl_accession", "drug_name"))
    ik = component_inchikeys()
    exact, conn = {}, {}
    for c, k in ik.items():
        exact.setdefault(k, []).append(c)
        conn.setdefault(k[:14], []).append(c)
    rows = []
    for r in pairs.itertuples():
        for c in conn.get(r.inchikey[:14], []):
            rows.append((r.accession, r.drug_chembl_id, c, "exact" if c in exact.get(r.inchikey, []) else "connectivity"))
    pc = pd.DataFrame(rows, columns=["accession", "drug_chembl_id", "comp", "tier"]).drop_duplicates()
    print(f"{pairs.drug_chembl_id.nunique()} drugs, {pairs[pairs.inchikey.str[:14].isin(conn)].drug_chembl_id.nunique()} with a PDB component "
          f"({pairs[pairs.inchikey.isin(exact)].drug_chembl_id.nunique()} exact); {pc[['accession','drug_chembl_id']].drop_duplicates().shape[0]} pairs to look up")
    own = {}
    for i, acc in enumerate(sorted(pc.accession.unique())):
        own[acc] = own_entities(acc)
    centry = {c: set(comp_entries(c)) for c in sorted(pc.comp.unique())}
    jobs_ent = []
    for acc, comp in pc[["accession", "comp"]].drop_duplicates().itertuples(index=False):
        for e in own[acc]:
            if e.split("_")[0] in centry[comp]:
                jobs_ent.append((acc, comp, e))
    print(f"{len(jobs_ent)} (target entity, component) co-occurrences in {len({e.split('_')[0] for _, _, e in jobs_ent})} entries")
    ents = sorted({e for _, _, e in jobs_ent})
    info = entity_info_cached("rcsb/entity_info_drug_structures", ents)
    asyms = {}          # (entry, accession, component) -> chains of every entity of the accession in the entry
    for acc, comp, e in jobs_ent:
        if e in info:
            asyms.setdefault((e.split("_")[0], acc, comp), set()).update(info[e]["rcsb_polymer_entity_container_identifiers"]["asym_ids"])
    jobs = {}
    for (pdb, acc, comp), a in sorted(asyms.items()):
        jobs.setdefault(pdb, []).append((acc, comp, sorted(a)))
    with Pool(nproc) as pool:
        res = [x for part in pool.imap_unordered(process, sorted(jobs.items()), chunksize=8) for x in part]
    inst = pd.DataFrame(res)
    errors = inst[inst.fail.str.startswith("error")]
    if len(errors):
        raise SystemExit("entries that could not be processed:\n" + errors[["pdb", "fail"]].to_string(index=False))
    inst = inst.sort_values(["pdb", "accession", "comp", "ligand"], na_position="first").reset_index(drop=True)
    meta = {}
    for e, v in info.items():
        ei = v["entry"]["rcsb_entry_info"]
        meta[e.split("_")[0]] = ((ei.get("resolution_combined") or [None])[0], ei.get("experimental_method"))
    inst["resolution"] = inst.pdb.map(lambda p: meta.get(p, (None, None))[0])
    inst["method"] = inst.pdb.map(lambda p: meta.get(p, (None, None))[1])
    inst.to_csv(f"{OUT}/3_drug_structures.tsv", sep="\t", index=False)
    print("failures:", inst[inst.fail != ""].fail.str[:45].value_counts().to_dict())
    ok = inst[(inst.fail == "") & (inst.n_contact_target >= MIN_CONTACT)].merge(pc, on=["accession", "comp"])
    g = ok.groupby(["accession", "drug_chembl_id"])
    ev = g.agg(n_entries=("pdb", "nunique"), comps=("comp", lambda s: ",".join(sorted(set(s)))), tier=("tier", lambda s: "exact" if "exact" in set(s) else "connectivity"),
               min_interface_frac=("interface_frac", "min"), best_resolution=("resolution", "min")).reset_index()
    out = pairs.merge(ev, on=["accession", "drug_chembl_id"], how="left")
    out["n_entries"] = out.n_entries.fillna(0).astype(int)
    out.to_csv(f"{OUT}/3_drug_target_pairs_with_structures.tsv", sep="\t", index=False)
    e = out[out.n_entries > 0]
    print(f"pairs with crystal evidence: {len(e)} of {len(out)}; proteins: {e.accession.nunique()} of {out.accession.nunique()}; drugs: {e.drug_chembl_id.nunique()}")
    print("  approved drugs only (phase 4): pairs", int((e.max_phase == 4).sum()), "proteins", e[e.max_phase == 4].accession.nunique())
    print("  exact tier: proteins", e[e.tier == "exact"].accession.nunique())


if __name__ == "__main__":
    main()
