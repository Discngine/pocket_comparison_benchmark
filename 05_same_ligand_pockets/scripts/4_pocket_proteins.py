"""Same-ligand pockets, step 4: which protein each ligand pocket is on. No structure is read; nothing is chosen.

Input : 05_same_ligand_pockets/intermediate/3_ligand_pockets.tsv (status ok)
        RCSB annotation of the entities (sequence, UniProt accessions; kept in cache/rcsb/same_ligand_entity_info.json.gz)
        cache/ecod/ecod.latest.domains.txt
        02_same_protein_pockets/same_protein_pockets.tsv, intermediate/2_same_protein_structures.tsv
Output: 05_same_ligand_pockets/intermediate/4_pocket_proteins.tsv, one row per ligand pocket:
          pocket, entity
          proteins           UniProt accessions of the entity (comma separated; empty if none)
          ecod_X             ECOD X group of the domain that holds most pocket residues (empty: chain not in ECOD)
          ecod_second_X      X group of a second domain with >= 20 % of the pocket residues, if any
          target             accession, if the chain is a pocket of 02_same_protein_pockets (a structure of a target)
          in_target_pocket   then: fraction of the residues of the ligand pocket that are residues of the target's pocket

ECOD assignment as in 03_target_pairs step 3 (same code).
"""
import importlib
import json
import os
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
sys.path.insert(0, f"{ROOT}/03_target_pairs/scripts")
from common import entity_info_cached, read_tsv  # noqa: E402

ecod = importlib.import_module("3_ecod_domains")
OUT = f"{ROOT}/05_same_ligand_pockets/intermediate"


def main():
    P = read_tsv(f"{OUT}/3_ligand_pockets.tsv", text=("comp", "ligand_chain", "ligand_auth", "label_chain", "auth_chain", "residues", "label_seq", "pocket_seq"))
    P = P[P.status == "ok"]
    info = entity_info_cached("rcsb/same_ligand_entity_info", sorted(P.entity.unique()))
    E = pd.read_csv(ecod.ECOD, sep="\t", skiprows=5, dtype=str, keep_default_na=False, usecols=["uid", "f_id", "pdb", "chain", "seqid_range"])
    E["pdb"] = E.pdb.str.upper()
    E = E[E.pdb.isin(set(P.pdb))]
    E["X"] = E.f_id.str.split(".").str[0]
    by = {k: g for k, g in E.groupby(["pdb", "chain"])}
    S = read_tsv(f"{ROOT}/02_same_protein_pockets/same_protein_pockets.tsv", text=("label_chain", "auth_chain", "ligands", "auth_res"))
    target_of = {(r.pdb, r.label_chain): r.target for r in S.itertuples()}
    T = read_tsv(f"{ROOT}/02_same_protein_pockets/intermediate/2_same_protein_structures.tsv", text=("chains", "label_seq"))
    T = T[T.status == "ok"].set_index(["target", "entity"]).label_seq
    rows = []
    for p in P.itertuples():
        pos = json.loads(p.label_seq)
        row = dict(pocket=p.pocket, entity=p.entity, proteins=",".join((info.get(p.entity) or {}).get("rcsb_polymer_entity_container_identifiers", {}).get("uniprot_ids") or []))
        if (p.pdb, p.auth_chain) in by:
            dom = ecod.pocket_domains(by[(p.pdb, p.auth_chain)], pos)
            if dom[0][0] > 0:
                second = [d.X for c, d in dom[1:] if c >= ecod.SECOND and d.X != dom[0][1].X]
                row.update(ecod_X=dom[0][1].X, ecod_second_X=second[0] if second else "")
        t = target_of.get((p.pdb, p.label_chain))
        if t:
            own = set(json.loads(T[(t, p.entity)]))
            row.update(target=t, in_target_pocket=round(sum(x in own for x in pos) / len(pos), 3))
        rows.append(row)
    D = pd.DataFrame(rows).reindex(columns=["pocket", "entity", "proteins", "ecod_X", "ecod_second_X", "target", "in_target_pocket"])
    D.to_csv(f"{OUT}/4_pocket_proteins.tsv", sep="\t", index=False)
    t = D[D.target.notna()]
    print(f"4_pocket_proteins.tsv: {len(D)} ligand pockets; with a UniProt accession {int((D.proteins != '').sum())}; in ECOD {int(D.ecod_X.notna().sum())}")
    print(f"  on a pocket chain of a target: {len(t)}; fraction of the ligand pocket inside the target's pocket: >= 0.5 in {int((t.in_target_pocket >= .5).sum())}, "
          f"0 in {int((t.in_target_pocket == 0).sum())}, median {t.in_target_pocket.median()}")


if __name__ == "__main__":
    main()
