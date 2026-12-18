"""Set 1, step 2: the PDB structures of each target's own protein whose sequence holds the reference pocket.

Input : 02_same_protein_pockets/intermediate/1_reference_pockets.tsv
Output: 02_same_protein_pockets/intermediate/2_same_protein_structures.tsv, one row per (target, PDB entity of its accession):
          target, pdb, entity            UniProt accession of the target, PDB entry, entity ('1ABC_1')
          chains                         mmCIF chains (label_asym_id) of the entity, comma separated
          method, resolution             of the entry
          status                         'ok', or why the entity is not used:
                                           'quality'             not X-ray / EM / neutron at <= 3.5 A
                                           'pocket not covered'  a pocket position is missing from the entity sequence
          label_seq                      the pocket residues as positions in the entity sequence (status ok / quality)
          aligned_pocket                 the amino acids of the entity at these positions, in the order of the pocket
          n_pocket_diff                  how many of them differ from the reference pocket (0 = identical pocket)

Same protein = the entity is assigned to the UniProt accession of the target by RCSB / SIFTS. Nothing else is
searched: no sequence search, no homologues (they belong to the homologue set). No ligand is required.
Pocket positions: the full UniProt sequence of the target is aligned to the entity sequence (common.align_map); the
entity holds the pocket if every UniProt position of the reference pocket is aligned. A construct with another domain
of the protein only is therefore 'pocket not covered'. Mutated pocket residues are kept and counted (n_pocket_diff).
This is the rule and the data (same queries, same cache) that the target stage used to count 'entries holding the
pocket'; the script checks that its count per target equals that number.
"""
import json
import os
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")   # shared code
from common import RCSB_SEARCH, align_map, cached, entity_info_cached, post_json, quality_ok, uniprot_sequence  # noqa: E402

OUT = f"{ROOT}/02_same_protein_pockets/intermediate"


def own_entities(acc):
    """Polymer entities ('1ABC_1') that RCSB maps to a UniProt accession (same query and cache as the target stage)."""
    a = "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers"
    def term(attr, value):
        return {"type": "terminal", "service": "text", "parameters": {"attribute": attr, "operator": "exact_match", "value": value}}
    q = {"query": {"type": "group", "logical_operator": "and", "nodes": [term(a + ".database_accession", acc), term(a + ".database_name", "UniProt")]},
         "return_type": "polymer_entity", "request_options": {"return_all_hits": True, "results_verbosity": "compact"}}
    return cached(f"rcsb/entities_of_accession/{acc}", lambda: post_json(RCSB_SEARCH, q).get("result_set", []))


def main():
    T = pd.read_csv(f"{OUT}/1_reference_pockets.tsv", sep="\t", dtype=str, keep_default_na=False)
    own = {a: sorted(own_entities(a)) for a in T.accession}
    info = entity_info_cached("rcsb/entity_info_own_entities", sorted({e for v in own.values() for e in v}))
    rows = []
    for t in T.itertuples():
        useq, upos = uniprot_sequence(t.accession), json.loads(t.uniprot_pos)
        for e in own[t.accession]:
            v = info.get(e)
            if not v:
                continue                                   # entity no longer served by RCSB
            ei = v["entry"]["rcsb_entry_info"]
            row = dict(target=t.accession, pdb=e.split("_")[0], entity=e, chains=",".join(v["rcsb_polymer_entity_container_identifiers"]["asym_ids"]),
                       method=ei.get("experimental_method"), resolution=(ei.get("resolution_combined") or [None])[0])
            seq = ((v.get("entity_poly") or {}).get("pdbx_seq_one_letter_code_can") or "").replace("\n", "")
            amap = align_map(useq, seq)[0] if seq else {}
            if not all(p in amap for p in upos):
                rows.append(dict(row, status="pocket not covered"))
                continue
            aligned = "".join(amap[p][1] for p in upos)
            rows.append(dict(row, status="ok" if quality_ok(row["method"], row["resolution"]) else "quality",
                             label_seq=json.dumps([amap[p][0] for p in upos]), aligned_pocket=aligned,
                             n_pocket_diff=sum(a != b for a, b in zip(aligned, t.pocket_seq))))
    H = pd.DataFrame(rows).sort_values(["target", "pdb", "entity"])
    H.to_csv(f"{OUT}/2_same_protein_structures.tsv", sep="\t", index=False)
    ok = H[H.status == "ok"]
    print(f"2_same_protein_structures.tsv: {len(H)} entities of {H.target.nunique()} targets in {H.pdb.nunique()} entries")
    print("  status:", H.status.value_counts().to_dict())
    print(f"  ok: {len(ok)} entities, {ok.pdb.nunique()} entries; identical pocket {int((ok.n_pocket_diff == 0).sum())}, 1-2 differences {int(ok.n_pocket_diff.between(1, 2).sum())}, more {int((ok.n_pocket_diff > 2).sum())}")
    per = ok.groupby("target").pdb.nunique()
    print(f"  entries per target: min {per.min()}, median {per.median():.0f}, max {per.max()}")
    # consistency with the target stage (column PocketEntries of 01_targets/intermediate/5_target_list.csv)
    L = pd.read_csv(f"{ROOT}/01_targets/intermediate/5_target_list.csv", sep=";", dtype=str, keep_default_na=False).set_index("Accession").PocketEntries.astype(int)
    bad = [(a, int(per.get(a, 0)), int(L[a])) for a in T.accession if per.get(a, 0) != L[a]]
    if bad:
        raise SystemExit(f"entries per target differ from the target stage: {bad[:10]}")
    print("  entries per target equal the target stage's PocketEntries for all targets")


if __name__ == "__main__":
    main()
