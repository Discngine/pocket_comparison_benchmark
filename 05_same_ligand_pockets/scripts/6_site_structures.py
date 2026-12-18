"""Same-ligand pockets, step 6: the other structures of the protein of every site. No structure is read.

A site (step 5) exists in every structure of its protein, whatever is bound there. This step lists those structures
and carries the residues of the site over by sequence alignment.

Input : 05_same_ligand_pockets/same_ligand_sites.tsv, intermediate/3_ligand_pockets.tsv
        RCSB: the entities of a UniProt accession and their annotation (kept in cache/)
Output: 05_same_ligand_pockets/intermediate/6_site_structures.tsv  one row per (site, entity of its protein): site,
                                                                   protein, pdb, entity, status, label_seq (JSON),
                                                                   mapped_pocket

Rules
  protein      a site is followed only if its protein is a UniProt accession (the chain has exactly one).
  structures   every PDB entity annotated with that accession (as in 02_same_protein_pockets step 2), X-ray / EM /
               neutron at <= 3.5 A.
  mapping      local alignment (Smith-Waterman, BLOSUM62, 11/1) of the entity of the site with the other entity; every
               residue of the site must be aligned ('site not covered') to the same amino acid ('site differs').
Usage: 6_site_structures.py [processes]
"""
import importlib
import json
import os
import sys
from multiprocessing import Pool

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
sys.path.insert(0, f"{ROOT}/02_same_protein_pockets/scripts")
from common import align_map, entity_info_cached, quality_ok, read_tsv  # noqa: E402

own_entities = importlib.import_module("2_same_protein_structures").own_entities
HERE = f"{ROOT}/05_same_ligand_pockets"
OUT = f"{HERE}/intermediate"
seq_of = lambda v: ((v or {}).get("entity_poly") or {}).get("pdbx_seq_one_letter_code_can", "").replace("\n", "")  # noqa: E731


def align(job):
    src, pos, pseq, dst = job
    amap = align_map(src, dst)[0]
    mp = [amap.get(p) for p in pos]
    if None in mp:
        return "site not covered", None, None
    mapped = "".join(x[1] for x in mp)
    return ("ok" if mapped == pseq else "site differs"), [x[0] for x in mp], mapped


def main():
    S = pd.read_csv(f"{HERE}/same_ligand_sites.tsv", sep="\t", keep_default_na=False)
    P = read_tsv(f"{OUT}/3_ligand_pockets.tsv", text=("comp", "ligand_chain", "ligand_auth", "label_chain", "auth_chain", "residues", "label_seq", "pocket_seq"))
    P = P[P.status == "ok"].set_index("pocket")
    sites = S[~S.protein.str.startswith("entity ")]
    ents = {a: sorted(own_entities(a)) for a in sorted(sites.protein.unique())}
    info = entity_info_cached("rcsb/same_ligand_entity_info_sites", sorted({e for v in ents.values() for e in v} | set(P.entity[sites.site])))
    rows, jobs = [], []
    for s in sites.itertuples():
        src = seq_of(info.get(P.entity[s.site]))
        for e in ents[s.protein]:
            v = info.get(e)
            if not v:
                continue
            ei = v["entry"]["rcsb_entry_info"]
            row = dict(site=s.site, protein=s.protein, pdb=e.split("_")[0], entity=e)
            if not quality_ok(ei.get("experimental_method"), (ei.get("resolution_combined") or [None])[0]):
                row["status"] = "quality"
            else:
                jobs.append((len(rows), (src, json.loads(P.label_seq[s.site]), P.pocket_seq[s.site], seq_of(v))))
            rows.append(row)
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 8) as pool:
        res = pool.map(align, [j for _, j in jobs], chunksize=100)
    for (i, _), (status, pos, mapped) in zip(jobs, res):
        rows[i].update(status=status, label_seq=json.dumps(pos) if pos else None, mapped_pocket=mapped)
    D = pd.DataFrame(rows).sort_values(["site", "pdb", "entity"])
    D.to_csv(f"{OUT}/6_site_structures.tsv", sep="\t", index=False)
    ok = D[D.status == "ok"]
    n = ok.groupby("protein").pdb.nunique().sort_values(ascending=False)
    print(f"sites: {len(S)}; with a UniProt accession {len(sites)}, on {sites.protein.nunique()} proteins")
    print(f"6_site_structures.tsv: {len(D)} (site, entity) rows; status {D.status.value_counts().to_dict()}")
    print(f"  ok: {ok.pdb.nunique()} entries; entries per protein: median {int(n.median())}, max {n.max()}; most: {n.head(8).to_dict()}")


if __name__ == "__main__":
    main()
