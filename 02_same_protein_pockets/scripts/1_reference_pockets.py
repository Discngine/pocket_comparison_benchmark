"""Set 1, step 1: the reference pockets in the three residue numberings the later steps need.

Input : 01_targets/reference_set.tsv (accession, pdb, chain, residues in author numbering) and the PDB entries it names
Output: 02_same_protein_pockets/intermediate/1_reference_pockets.tsv, one row per target:
          accession, ref_pdb, auth_chain    as in reference_set.tsv
          label_chain, entity               mmCIF chain (label_asym_id) and entity ('1ABC_1') of that chain
          n_res, pocket_seq                 number of pocket residues, their one-letter codes in list order
          auth_res                          the residues as listed (author number + insertion code)
          label_seq                         the same residues as positions in the entity sequence (label_seq_id)
          uniprot_pos                       the same residues as positions in the UniProt sequence of the accession
          unp_start, unp_end                first and last UniProt position covered by the reference chain's sequence
Nothing is selected here: the residues are taken as listed. UniProt positions come from the alignment of the entity
sequence (SEQRES) to the UniProt sequence (common.align_map), the same alignment the target stage used.
The script stops if a listed residue is not found, is not on one chain, or does not align to UniProt: that cannot
happen for a reference set written by 01_targets/run.sh.
"""
import json
import os
import sys

import gemmi
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")   # shared code
from common import align_map, one, read_structure, uniprot_sequence  # noqa: E402
from fpocket_local import polymer_residues  # noqa: E402


def main():
    data = pd.read_csv(f"{ROOT}/01_targets/reference_set.tsv", sep="\t", dtype=str, keep_default_na=False)
    rows = []
    for t in data.itertuples():
        st = read_structure(t.pdb)
        sel, missing = polymer_residues(st, t.chain, t.residues.split(","))
        subs = {r.subchain for r in sel}
        if missing or len(subs) != 1:
            raise SystemExit(f"{t.accession} {t.pdb}: residues not found on one polymer chain ({missing})")
        sub = subs.pop()
        ent = st.get_entity_of(st[0].get_subchain(sub))
        useq = uniprot_sequence(t.accession)
        amap, ident, span = align_map(useq, gemmi.one_letter_code(ent.full_sequence))
        back = {s[0]: q for q, s in amap.items()}
        unp = [back.get(r.label_seq) for r in sel]
        if None in unp or any(useq[u - 1] != one(r.name) for r, u in zip(sel, unp)):
            raise SystemExit(f"{t.accession} {t.pdb}: a pocket residue is not the UniProt residue at its aligned position")
        rows.append(dict(accession=t.accession, ref_pdb=t.pdb.upper(), auth_chain=t.chain, label_chain=sub, entity=f"{t.pdb.upper()}_{ent.name}",
                         n_res=len(sel), pocket_seq="".join(one(r.name) for r in sel),
                         auth_res=json.dumps([f"{r.seqid.num}{r.seqid.icode.strip()}" for r in sel]),
                         label_seq=json.dumps([r.label_seq for r in sel]), uniprot_pos=json.dumps(unp), unp_start=span[0], unp_end=span[1]))
    out = pd.DataFrame(rows)
    out.to_csv(f"{ROOT}/02_same_protein_pockets/intermediate/1_reference_pockets.tsv", sep="\t", index=False)
    print(f"1_reference_pockets.tsv: {len(out)} targets; pocket residues {out.n_res.min()}-{out.n_res.max()}, median {out.n_res.median():.0f}")


if __name__ == "__main__":
    main()
