"""Final step of the target stage: reference_set.tsv, the method-agnostic definition of the benchmark targets.

Input : 01_targets/intermediate/5_target_list.csv (target, reference entry, chain, reference ligand; written by 5_target_list.py)
Output: reference_set.tsv   one row per target, four columns:
          accession   UniProt accession of the target
          pdb         PDB entry of the reference structure
          chain       author chain of the pocket
          residues    the pocket: author residue numbers (with insertion code), comma separated
        Nothing else is needed to define a target: the later steps derive everything from these four columns and the
        PDB entry (pipeline/01_reference_pockets.py). A file with these columns from any other source works the same.

The pocket is the fpocket explicit pocket of the reference ligand (fpocket_local.py: the command 3decision runs, docker
image fpocket/fpocket, on the RCSB mmCIF file), polymer residues of the reference chain.
Annotations of the targets (gene, reference ligand, drug, track, ECOD group) are in 01_targets/intermediate/5_target_list.csv.
"""
import os
import sys

import gemmi
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "shared_code"))   # shared code
from common import ROOT, read_structure  # noqa: E402
from fpocket_local import chain_residues, explicit_pocket, polymer_residues  # noqa: E402


def main():
    data = pd.read_csv(f"{ROOT}/01_targets/intermediate/5_target_list.csv", sep=";", dtype=str, keep_default_na=False)
    rows = []
    for t in data.itertuples():
        pk = explicit_pocket(t.PDBCode, t.Ligand)
        if pk["status"] != "ok":
            raise SystemExit(f"{t.Accession} {t.PDBCode} {t.Ligand}: fpocket {pk['status']}")
        poly = dict(pk, residues=[r for r in pk["residues"] if gemmi.find_tabulated_residue(r[2]).is_amino_acid() or gemmi.find_tabulated_residue(r[2]).is_nucleic_acid()])
        own, other = chain_residues(poly, t.Chain)
        sel, missing = polymer_residues(read_structure(t.PDBCode), t.Chain, own)
        if other or missing or not sel:
            raise SystemExit(f"{t.Accession} {t.PDBCode}: pocket not on one polymer chain (should have been rejected by 4_select_reference.py)")
        rows.append(dict(accession=t.Accession, pdb=t.PDBCode.upper(), chain=t.Chain, residues=",".join(f"{r.seqid.num}{r.seqid.icode.strip()}" for r in sel)))
    out = pd.DataFrame(rows).sort_values("accession")
    out.to_csv(f"{ROOT}/01_targets/reference_set.tsv", sep="\t", index=False)
    print(f"reference_set.tsv: {len(out)} targets; residues per pocket: median {out.residues.str.count(',').add(1).median():.0f}")


if __name__ == "__main__":
    main()
