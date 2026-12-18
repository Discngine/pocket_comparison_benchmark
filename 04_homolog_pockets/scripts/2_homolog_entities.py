"""Homolog pockets, step 2: which hits are other proteins that hold the pocket, by sequence. No structure is read.

Input : 04_homolog_pockets/intermediate/1_sequence_hits.tsv, 02_same_protein_pockets/intermediate/1_reference_pockets.tsv,
        RCSB annotation of the hit entities (kept in cache/rcsb/homolog_entity_info.json.gz)
Output: 04_homolog_pockets/intermediate/2_homolog_entities.tsv, one row per (target, entity):
          target, pdb, entity, chains (label_asym_id), evalue
          protein            UniProt accession of the hit entity (RCSB / SIFTS)
          status             'ok'                  another protein, outside the target list, pocket fully mapped
                             'same protein'        the entity is the target itself (handled in 02_same_protein_pockets)
                             'other target'        the entity is another of the 204 targets (handled in 03_target_pairs:
                                                   its own reference pocket is used, not a mapped one)
                             'protein not unique'  no UniProt accession, or more than one (chimera): discarded
                             'quality'             method / resolution outside the quality rule
                             'pocket not covered'  a pocket position of the target is not aligned to a residue
          method, resolution
          seq_identity       identity over the aligned columns (target segment against the entity sequence)
          label_seq          the pocket in the sequence numbering of the entity (JSON, order of the reference pocket)
          mapped_pocket      the residues of the entity at those positions
          pocket_identity    fraction of pocket positions with the same residue as the target

Mapping: local alignment (Smith-Waterman, BLOSUM62, gap 11/1) of the target's UniProt segment (as searched in step 1)
with the deposited sequence of the entity; every pocket position of the target must be aligned to a residue.
"""
import json
import os
import sys
from multiprocessing import Pool

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
from common import align_map, entity_info_cached, quality_ok, read_tsv, uniprot_sequence  # noqa: E402

OUT = f"{ROOT}/04_homolog_pockets/intermediate"


def align(job):
    qseq, qpos, sseq = job
    amap, ident, _ = align_map(qseq, sseq)
    mp = [amap.get(p) for p in qpos]
    return None if None in mp else (round(ident, 3), [x[0] for x in mp], "".join(x[1] for x in mp))


def main():
    R = read_tsv(f"{ROOT}/02_same_protein_pockets/intermediate/1_reference_pockets.tsv", text=("auth_chain", "label_chain", "auth_res", "label_seq")).set_index("accession")
    H = pd.read_csv(f"{OUT}/1_sequence_hits.tsv", sep="\t")
    info = entity_info_cached("rcsb/homolog_entity_info", sorted(H.entity.unique()))
    targets = set(R.index)
    seg = {a: (uniprot_sequence(a)[int(R.unp_start[a]) - 1:int(R.unp_end[a])], [u - int(R.unp_start[a]) + 1 for u in json.loads(R.uniprot_pos[a])]) for a in R.index}
    rows, jobs = [], []
    for h in H.itertuples():
        v = info.get(h.entity)
        if not v:
            continue                                   # entity no longer served by RCSB
        ids = v["rcsb_polymer_entity_container_identifiers"]
        acc = ids.get("uniprot_ids") or []
        ei = v["entry"]["rcsb_entry_info"]
        row = dict(target=h.target, pdb=h.pdb, entity=h.entity, chains=",".join(ids["asym_ids"]), evalue=h.evalue, protein=",".join(acc),
                   method=ei.get("experimental_method"), resolution=(ei.get("resolution_combined") or [None])[0])
        seq = ((v.get("entity_poly") or {}).get("pdbx_seq_one_letter_code_can") or "").replace("\n", "")
        if h.target in acc:
            row["status"] = "same protein"
        elif len(acc) != 1:
            row["status"] = "protein not unique"
        elif acc[0] in targets:
            row["status"] = "other target"
        elif not quality_ok(row["method"], row["resolution"]):
            row["status"] = "quality"
        else:
            jobs.append((len(rows), (seg[h.target][0], seg[h.target][1], seq)))
        rows.append(row)
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 8) as pool:
        res = pool.map(align, [j for _, j in jobs], chunksize=200)
    for (i, _), r in zip(jobs, res):
        if r is None:
            rows[i]["status"] = "pocket not covered"
        else:
            ref = R.pocket_seq[rows[i]["target"]]
            rows[i].update(status="ok", seq_identity=r[0], label_seq=json.dumps(r[1]), mapped_pocket=r[2], pocket_identity=round(sum(a == b for a, b in zip(r[2], ref)) / len(ref), 3))
    D = pd.DataFrame(rows).sort_values(["target", "pdb", "entity"])
    D.to_csv(f"{OUT}/2_homolog_entities.tsv", sep="\t", index=False)
    ok = D[D.status == "ok"]
    n = ok.groupby("target").pdb.nunique().reindex(sorted(targets), fill_value=0)
    print(f"2_homolog_entities.tsv: {len(D)} (target, entity) rows; status {D.status.value_counts().to_dict()}")
    print(f"  ok: {len(ok)} rows, {ok.entity.nunique()} entities in {ok.pdb.nunique()} entries, {ok.protein.nunique()} proteins; targets with at least one: {int((n > 0).sum())}; entries per target median {int(n.median())}, max {n.max()}")
    pi = ok.pocket_identity
    print(f"  pocket identity of the ok rows: 1.0: {int((pi == 1).sum())}, 0.9-1: {int(((pi >= .9) & (pi < 1)).sum())}, 0.7-0.9: {int(((pi >= .7) & (pi < .9)).sum())}, 0.5-0.7: {int(((pi >= .5) & (pi < .7)).sum())}, below 0.5: {int((pi < .5).sum())}")


if __name__ == "__main__":
    main()
