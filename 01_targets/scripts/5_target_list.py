"""The target list of the benchmark, from the references of both tracks.

Input : 01_targets/intermediate/4_reference.tsv, cache/ecod/ecod.latest.domains.txt (the ECOD domain list of stage 3; here only to annotate the targets)
Output: 01_targets/intermediate/5_target_list.csv  the targets of the benchmark (';' separated), read by 6_reference_pockets.py
        01_targets/intermediate/5_all_proteins.tsv every protein of either track: in the benchmark or not, and why

Inclusion (the same for both tracks)
  A reference (4_reference.tsv, status ok) and >= 5 PDB entries that hold the pocket: entries with an entity of the
  accession (RCSB / SIFTS) that pass the quality rule (X-ray / EM / neutron, resolution <= 3.5 A) and whose entity
  sequence covers every template residue (local alignment of the UniProt sequence to the entity sequence; all UniProt
  positions of the template aligned). Entries of the protein that hold another domain only do not count.
  Orthologues: a non-human protein with the same gene name (UniProt, case ignored) as a human protein of the list is
  left out if >= 90 % of the pocket residues are identical, in both directions (each reference pocket mapped on the
  other UniProt sequence by alignment). Otherwise both stay, and each names the other (columns human_orthologue,
  other_species).
  n_quality_entries (all entries of the accession passing the quality rule) is reported, not used.
Source column   'DUD-E'           DUD-E target, no drug of ChEMBL seen in a structure of it
                'DUD-E + drug'    DUD-E target that the drug track finds as well
                'drug'            found by the drug track only
The reference (entry, chain, ligand) of a DUD-E target is the DUD-E one whenever it is valid (4_select_reference.py).
"""
import importlib
import json
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "shared_code"))   # shared code
own_entities = importlib.import_module("3_drug_structures").own_entities
from common import ROOT, align_map, entity_info_cached, quality_ok, read_structure, uniprot_name, uniprot_sequence  # noqa: E402
from fpocket_local import polymer_residues  # noqa: E402

OUT = f"{ROOT}/01_targets/intermediate"
MIN_ENTRIES = 5
SAME_POCKET = 0.9          # fraction of identical pocket residues above which two orthologues are one target


def pocket_identity(a, positions, b):
    """Fraction of the pocket positions of protein a that align to the same amino acid in protein b (UniProt sequences)."""
    sa = uniprot_sequence(a)
    m = align_map(sa, uniprot_sequence(b))[0]
    return sum(p in m and m[p][1] == sa[p - 1] for p in positions) / len(positions)


def main():
    R = pd.read_csv(f"{OUT}/4_reference.tsv", sep="\t", dtype={"ref_chain": str}, keep_default_na=False, na_values=[""])
    R["dude"] = R.dude.fillna("")
    accs = sorted(R.accession)
    own = {a: own_entities(a) for a in accs}
    ents = sorted({e for v in own.values() for e in v})
    einfo = entity_info_cached("rcsb/entity_info_own_entities", ents)
    n_q, n_p = {}, {}
    upos = {r.accession: [int(x) for x in json.loads(r.uniprot_positions)] for r in R[R.status == "ok"].itertuples()}
    for a in accs:
        ok, holds = set(), set()
        for e in own[a]:
            v = einfo.get(e)
            if v:
                ei = v["entry"]["rcsb_entry_info"]
                if quality_ok(ei.get("experimental_method"), (ei.get("resolution_combined") or [None])[0]):
                    ok.add(e.split("_")[0])
                    seq = ((v.get("entity_poly") or {}).get("pdbx_seq_one_letter_code_can") or "").replace("\n", "")
                    if a in upos and seq and e.split("_")[0] not in holds:
                        amap = align_map(uniprot_sequence(a), seq)[0]
                        if all(p in amap for p in upos[a]):
                            holds.add(e.split("_")[0])
        n_q[a], n_p[a] = len(ok), len(holds)
    R["n_quality_entries"] = R.accession.map(n_q)
    R["n_pocket_entries"] = R.accession.map(n_p)
    # ECOD homology group of the domain that holds most pocket residues of the reference chain
    def ecod_ranges(text):                       # 'A:12-80,A:95-140' -> [(12, 80), (95, 140)]
        out = []
        for part in str(text).split(","):
            try:
                lo, hi = part.split(":")[-1].rsplit("-", 1)
                out.append((int(lo), int(hi)))
            except ValueError:
                pass
        return out
    E = pd.read_csv(f"{ROOT}/cache/ecod/ecod.latest.domains.txt", sep="\t", skiprows=5, dtype=str, keep_default_na=False, usecols=["f_id", "pdb", "chain", "seqid_range", "x_name", "h_name"])
    E["pdb"] = E.pdb.str.upper()
    E = E[E.pdb.isin(set(R.ref_pdb.dropna()))]
    f = E.f_id.str.split(".", expand=True)
    E["X"], E["H"] = f[0], f[0] + "." + f[1]
    fam = {}
    for r in R[R.status == "ok"].itertuples():
        st = read_structure(r.ref_pdb)
        res, _ = polymer_residues(st, r.ref_chain, json.loads(r.auth_res))
        lseq = [x.label_seq for x in res]
        best = (0.0, None)
        for x in E[(E.pdb == r.ref_pdb) & (E.chain == r.ref_chain)].itertuples():
            c = sum(any(lo <= p <= hi for lo, hi in ecod_ranges(x.seqid_range)) for p in lseq) / len(lseq)
            if c > best[0]:
                best = (c, x)
        if best[1] is not None:
            fam[r.accession] = (best[1].H, best[1].h_name, best[1].X, round(best[0], 2))
    for i, col in enumerate(["ecod_H", "ecod_H_name", "ecod_X", "ecod_pocket_coverage"]):
        R[col] = R.accession.map(lambda a: fam.get(a, ("NA", "not in ECOD", "NA", None))[i])
    names = {a: uniprot_name(a) for a in accs}
    R["gene"] = R.accession.map(lambda a: names[a][0])
    R["protein"] = R.accession.map(lambda a: names[a][1])
    R["organism"] = R.accession.map(lambda a: names[a][2])
    R["source"] = [("DUD-E + drug" if d and t else "DUD-E" if d else "drug") for d, t in zip(R.dude, R.in_drug_track)]
    # orthologues: a non-human protein with the gene name of a human protein of the list and the same pocket is left out
    R["human_orthologue"] = ""
    R["other_species"] = ""
    cand = R[(R.status == "ok") & (R.n_pocket_entries >= MIN_ENTRIES)]
    human = {r.gene.upper(): r.accession for r in cand.itertuples() if r.organism == "Homo sapiens" and r.gene}
    same_as = {}
    for r in cand.itertuples():
        h = human.get((r.gene or "").upper())
        if h and r.organism != "Homo sapiens":
            f = min(pocket_identity(r.accession, upos[r.accession], h), pocket_identity(h, upos[h], r.accession))
            R.loc[R.accession == r.accession, "human_orthologue"] = f"{h} {f:.2f}"
            R.loc[R.accession == h, "other_species"] = f"{r.accession} {f:.2f}"
            if f >= SAME_POCKET:
                same_as[r.accession] = (h, f)
    reason = []
    for r in R.itertuples():
        if r.status != "ok":
            reason.append(f"no valid reference ({r.note})")
        elif r.n_pocket_entries < MIN_ENTRIES:
            reason.append(f"{r.n_pocket_entries} entries with the pocket (< {MIN_ENTRIES})")
        elif r.accession in same_as:
            reason.append(f"same pocket as the human protein {same_as[r.accession][0]} (pocket residues identical: {same_as[r.accession][1]:.2f})")
        else:
            reason.append("")
    R["excluded_because"] = reason
    R["in_benchmark"] = R.excluded_because == ""
    R.to_csv(f"{OUT}/5_all_proteins.tsv", sep="\t", index=False)
    B = R[R.in_benchmark].sort_values(["source", "accession"])
    cols = dict(accession="Accession", ref_pdb="PDBCode", ref_chain="Chain", ref_ligand="Ligand", source="Source", dude="DudeName", gene="Gene", protein="Protein",
                organism="Organism", ref_track="ReferenceFrom", seed_rank="SeedRank", ref_drug="RefDrug", ref_drug_chembl_id="RefDrugChEMBL", ref_drug_phase="RefDrugPhase",
                n_res="PocketResidues", other_chain_frac="OtherChainFraction", pocket_hetero="PocketHetero", n_pocket_entries="PocketEntries", n_quality_entries="QualityEntries",
                n_drugs_with_structure="DrugsWithStructure", n_approved_drugs_with_structure="ApprovedDrugsWithStructure", ecod_H="EcodH", ecod_H_name="EcodHName",
                flags="Flags")
    B[list(cols)].rename(columns=cols).to_csv(f"{OUT}/5_target_list.csv", sep=";", index=False)
    print(f"proteins of either track: {len(R)}; in the target list: {len(B)}  {B.source.value_counts().to_dict()}")
    print("excluded:", R[~R.in_benchmark].assign(k=R.excluded_because.str.replace(r"^\d+ ", "", regex=True).str.split(" \\(").str[0]).groupby(["source", "k"]).size().to_dict())
    print(f"reference from: {B.ref_track.value_counts().to_dict()}; not the first seed: {int((B.seed_rank > 1).sum())}; flags: {B['flags'].fillna('').str.split(',').explode().replace('', pd.NA).dropna().value_counts().to_dict()}")
    print(f"ECOD homology groups: {B[B.ecod_H != 'NA'].ecod_H.nunique()}; not in ECOD: {int((B.ecod_H == 'NA').sum())}; largest: {(B.ecod_H + ' ' + B.ecod_H_name.str[:30]).value_counts().head(6).to_dict()}")
    print(f"reference drug approved (drug-track references): {int((B.ref_drug_phase == 4).sum())}; organisms: {B.organism.value_counts().head(5).to_dict()}")


if __name__ == "__main__":
    main()
