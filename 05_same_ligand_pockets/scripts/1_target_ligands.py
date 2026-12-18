"""Same-ligand pockets, step 1: the drug-like ligands bound in the pockets of the targets. No structure is read.

Input : 02_same_protein_pockets/same_protein_pockets.tsv (column ligands: components in contact with >= 3 pocket residues)
        cache/wwpdb/components.cif.gz     wwPDB chemical component dictionary (downloaded if absent)
        cache/pdbe/cofactors.json   PDBe list of cofactor-like components (downloaded if absent)
Output: 05_same_ligand_pockets/intermediate/1_components.tsv      every PDB component: comp, type, n_heavy, smiles, ligand_class
        05_same_ligand_pockets/intermediate/1_target_ligands.tsv  one row per (target, pocket, drug-like component):
                                                                  target, pdb, label_chain, comp, n_pocket_contacts

ligand_class of a component, first rule that applies:
  not a ligand   polymer-linking component types (amino acids, nucleotides of polymers, saccharides), or SMILES not readable
  small          fewer than MIN_HEAVY heavy atoms
  additive       ions, solvents, buffers, cryo-protectants, detergents, common lipids (shared_code/common.py ADDITIVES
                 and EXTRA_ADDITIVES below)
  cofactor       in the PDBe cofactor list (Mukhopadhyay et al., Bioinformatics 2019), a heme, a flavin, or one of
                 MORE_COFACTORS (folates, glutathione, PLP, biotin, biopterin, thiamine diphosphate, nicotinamide)
  nucleotide     any nucleoside or nucleotide (base nitrogen on C1' of a furanose carrying a 5'-CH2: ATP, ADP, GDP, SAM
                 analogues ...), or a free nucleobase
  lipid-like     no ring and an unbranched chain of >= 6 carbon atoms
  drug-like      everything else
Only drug-like components are used in this stage.
"""
import gzip
import json
import os
import sys

import gemmi
import pandas as pd
import requests
from rdkit import Chem, RDLogger

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
from common import ADDITIVES, CACHE  # noqa: E402

RDLogger.DisableLog("rdApp.*")
OUT = f"{ROOT}/05_same_ligand_pockets/intermediate"
COMPONENTS = f"{CACHE}/wwpdb/components.cif.gz"
COMPONENTS_URL = "https://files.wwpdb.org/pub/pdb/data/monomers/components.cif.gz"
COFACTORS = f"{CACHE}/pdbe/cofactors.json"
COFACTORS_URL = "https://www.ebi.ac.uk/pdbe/api/pdb/compound/cofactors"
MIN_HEAVY = 10
EXTRA_ADDITIVES = set("""CXS SPM SPD PUT HED BIS TAM PIN MPO BCN BE7 B3P NHE CAD DTU DTV DTD TCE PE3 P2E PEU 2PG EPH PTY PEE PCW
POV LPP LHG PGV CDL PC1 PLC DMU LMU MC3 OLC MPG 78M 78N SQD DGD LMG BCR SPH S1P UPL D1D TLA MXE DIA 211 CM5 12P P15 1PS NDS
3CX T3A CE1 C10 SOG HTO B7G GYP MA4 LDA UMQ ZDM AE3 AE4 7PH 6PL LAP LPE""".split())
HEME_FLAVIN = set("HEM HEC HEA HEB HAS HDD HEO SRM COH MNH ZNH 1FH 2FH HNI DHE FAD FMN FDA RBF FNR 6FA FAS".split())
MORE_COFACTORS = set("GSH GDS GTT FOL DHF THG THF FON PLP PMP BTN H4B BH4 HBI TPP TDP NCA NIO".split())
BASES = {"ADE", "GUN", "URA", "CYT", "TDR", "HPA", "XAN"}
NUCLEOSIDE = Chem.MolFromSmarts("[#7;R]-[#6X4;R]1-[#8;R]-[#6X4;R](-[#6X4])-[#6;R]-[#6;R]1")
CHAIN6 = Chem.MolFromSmarts("[#6;!R]~[#6;!R]~[#6;!R]~[#6;!R]~[#6;!R]~[#6;!R]")


def fetch(url, path):
    if not os.path.exists(path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        r = requests.get(url, timeout=600)
        r.raise_for_status()
        with open(path, "wb") as f:
            f.write(r.content)


def components():
    fetch(COMPONENTS_URL, COMPONENTS)
    fetch(COFACTORS_URL, COFACTORS)
    cof = {c for v in json.load(open(COFACTORS)).values() for e in v for c in e["cofactors"]}
    rows = []
    for b in gemmi.cif.read(COMPONENTS):
        comp, ctype = b.name, (b.find_value("_chem_comp.type") or "").strip("'\"").upper()
        smiles = ""
        for r in b.find("_pdbx_chem_comp_descriptor.", ["type", "program", "descriptor"]):
            if r[0] == "SMILES_CANONICAL" and "OpenEye" in r[1]:
                smiles = gemmi.cif.as_string(r[2])
        mol = Chem.MolFromSmiles(smiles) if smiles else None
        heavy = mol.GetNumHeavyAtoms() if mol is not None else 0
        if ctype != "NON-POLYMER" or mol is None:
            cls = "not a ligand"
        elif heavy < MIN_HEAVY:
            cls = "small"
        elif comp in ADDITIVES or comp in EXTRA_ADDITIVES:
            cls = "additive"
        elif comp in cof or comp in HEME_FLAVIN or comp in MORE_COFACTORS:
            cls = "cofactor"
        elif comp in BASES or mol.HasSubstructMatch(NUCLEOSIDE):
            cls = "nucleotide"
        elif mol.GetRingInfo().NumRings() == 0 and mol.HasSubstructMatch(CHAIN6):
            cls = "lipid-like"
        else:
            cls = "drug-like"
        rows.append(dict(comp=comp, type=ctype, n_heavy=heavy, smiles=smiles, ligand_class=cls))
    return pd.DataFrame(rows).sort_values("comp")


def main():
    os.makedirs(OUT, exist_ok=True)
    C = components()
    C.to_csv(f"{OUT}/1_components.tsv", sep="\t", index=False)
    print(f"1_components.tsv: {len(C)} components; ligand_class {C.ligand_class.value_counts().to_dict()}")
    cls = dict(zip(C.comp, C.ligand_class))
    S = pd.read_csv(f"{ROOT}/02_same_protein_pockets/same_protein_pockets.tsv", sep="\t", dtype=str, keep_default_na=False)
    rows = [dict(target=r.target, pdb=r.pdb, label_chain=r.label_chain, comp=x.split(":")[0], n_pocket_contacts=int(x.split(":")[1]))
            for r in S.itertuples() for x in r.ligands.split(",") if x]
    L = pd.DataFrame(rows)
    L["ligand_class"] = [("peptide" if c == "PEPTIDE" else cls.get(c, "not in the dictionary")) for c in L.comp]
    print(f"components in contact with a pocket of a target: {len(L)} (pocket, component) rows, {L.comp.nunique()} components")
    print("  by class (rows / components):", {k: (int(v), L[L.ligand_class == k].comp.nunique()) for k, v in L.ligand_class.value_counts().items()})
    D = L[L.ligand_class == "drug-like"].drop(columns="ligand_class").sort_values(["target", "comp", "pdb", "label_chain"])
    D.to_csv(f"{OUT}/1_target_ligands.tsv", sep="\t", index=False)
    n = D.groupby("target").comp.nunique()
    print(f"1_target_ligands.tsv: {len(D)} rows; {D.comp.nunique()} drug-like components, {len(D.drop_duplicates(['target', 'comp']))} (target, component) pairs, "
          f"{D.target.nunique()} targets; components per target: median {int(n.median())}, max {n.max()}")
    print(f"  components bound to more than one target: {int((D.groupby('comp').target.nunique() > 1).sum())}")


if __name__ == "__main__":
    main()
