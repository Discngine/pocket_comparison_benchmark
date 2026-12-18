"""Reference structure, reference ligand and pocket of every protein: one rule for the DUD-E and the drug track.

Input : 01_targets/intermediate/1_dude_seeds.tsv (DUD-E track), 2_drug_target_pairs.tsv + 3_drug_structures.tsv (drug track: ChEMBL drug mechanisms seen
        in a PDB structure of the target), cache/wwpdb/comp_inchikey.json.gz
Output: 01_targets/intermediate/4_reference.tsv   one row per protein: the seed that was accepted, its pocket, flags
        01_targets/intermediate/4_seeds_examined.tsv       every seed that was examined, with the verdict of each check

A seed is (protein accession, PDB entry, ligand copy, chain). Seeds of a protein are examined in a fixed order and the
first valid one is the reference; so a reference that fails a check is replaced by the next one, by rule.

Order of the seeds of a protein
  1. DUD-E track, if the protein is a DUD-E target: the DUD-E crystal ligand in the DUD-E entry (1_dude_seeds.tsv), then
     the other copies of that ligand in the same entry bound to a chain of the same entity (fewest contacts to other
     chains first, then most contacts).
  2. drug track: drugs by clinical phase (highest first), then drugs with an exact chemical match before drugs with
     a same-connectivity match only, then the footprint of the drug's first copy (most residues in contact), then
     its resolution, then PDB id; within a drug its copies: exact matches first, then by resolution, PDB id, fewest
     contacts to other chains, most contacts, ligand id.
     Copies need >= 5 residues of the target chain within 4.5 A, X-ray / EM / neutron, resolution <= 3.5 A.
     A ligand copy that stands for two drugs is a seed of the higher-ranked drug only.
  At most MAX_SEEDS seeds per protein are examined.

Pocket of a seed: fpocket explicit pocket of the ligand copy (fpocket_local.py), polymer residues on the seed's chain.
Checks (all must hold for a valid seed; a seed that fails one is discarded, there is no exception)
  ligand        the ligand component is not on fpocket's list of hetero groups kept as part of the receptor
                (cofactors, metals, modified amino acids and nucleotides; fpocket_local.kept_hetero): fpocket would
                not remove it, and cofactors and modified residues are not reference ligands
  one_pose      the ligand copy is modelled in one conformation at full occupancy (no alternate locations, every atom
                with occupancy 1)
  single_chain  in the biological assembly (the first assembly of the entry that holds the ligand copy, built from its
                symmetry operators), every polymer residue within 4.5 A of the ligand is on the seed's chain
  pocket        fpocket returns a pocket
  size          >= 10 residues on the chain
  on_target     every pocket residue aligns to the UniProt sequence of the accession (no fusion partner, no insertion)
  wild_type     every pocket residue is the amino acid of the UniProt sequence at its aligned position (a reference
                with a mutated pocket residue is not accepted; a wrongly placed segment of a rearranged construct
                fails here as well)
  complete      every pocket residue is modelled with all its heavy atoms
  pocket_one_chain  no polymer residue of the fpocket pocket is on another chain of the deposited file
ligand, one_pose and single_chain are tested first; fpocket is not run for a seed that fails them.
Pocket residues are the residues of the fpocket pocket with an amino-acid or nucleotide name (gemmi residue table).
Reported, not a check: on_ligand_frac, the fraction of the chain's residues within 4.5 A of the ligand that are in the
pocket (>= 0.83 for every seed once ligands kept by fpocket are excluded).
If no seed of a protein passes all checks, the protein has no reference and is not a target.

Cofactors: the reference ligand is the DUD-E ligand or the drug, never a cofactor. Cofactors, metals and other hetero
groups that line the pocket are listed in `pocket_hetero`; they are not template residues.
Usage: .pixi/envs/default/bin/python 01_targets/scripts/4_select_reference.py [n_workers]
"""
import gzip
import json
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import gemmi
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "shared_code"))   # shared code
from common import AA3, ADDITIVES, CONTACT, NHEAVY, ROOT, component_inchikeys, quality_ok, read_structure, read_tsv, residue_atoms  # noqa: E402
from fpocket_local import differs_from_uniprot, explicit_pocket, kept_by_fpocket, polymer_residues, rkey, uniprot_positions  # noqa: E402

OUT = f"{ROOT}/01_targets/intermediate"
MIN_CONTACT = 5
MIN_POCKET = 10
MAX_SEEDS = 30


def is_polymer_residue(name):
    t = gemmi.find_tabulated_residue(name)
    return t.is_amino_acid() or t.is_nucleic_acid()


def drug_seeds():
    pairs = read_tsv(f"{OUT}/2_drug_target_pairs.tsv", text=("accession", "chembl_accession", "drug_name"))
    inst = read_tsv(f"{OUT}/3_drug_structures.tsv", text=("pdb", "accession", "comp", "ligand", "auth_chain", "label_chain"))
    inst = inst[inst.fail.isna()]
    ik = component_inchikeys()
    conn = {}
    for c, k in ik.items():
        conn.setdefault(k[:14], []).append(c)
    pc = pd.DataFrame([(r.accession, r.drug_chembl_id, c, "exact" if ik[c] == r.inchikey else "connectivity")
                       for r in pairs.itertuples() for c in conn.get(r.inchikey[:14], [])], columns=["accession", "drug_chembl_id", "comp", "tier"]).drop_duplicates()
    inst = inst[(inst.n_contact_target >= MIN_CONTACT) & pd.Series([quality_ok(m, r) for m, r in zip(inst.method, inst.resolution)], index=inst.index) & ~inst.comp.isin(ADDITIVES)]
    d = inst.merge(pc, on=["accession", "comp"]).merge(pairs[["accession", "drug_chembl_id", "drug_name", "max_phase", "action_type", "target_name", "organism"]].drop_duplicates(["accession", "drug_chembl_id"]),
                                                      on=["accession", "drug_chembl_id"])
    d["tier_rank"] = (d.tier != "exact").astype(int)
    # copies of a drug: exact matches first
    d = d.sort_values(["accession", "drug_chembl_id", "tier_rank", "resolution", "pdb", "interface_frac", "n_contact_target", "ligand"],
                      ascending=[True, True, True, True, True, True, False, True])
    d["copy_rank"] = d.groupby(["accession", "drug_chembl_id"]).cumcount()
    best = d[d.copy_rank == 0].sort_values(["accession", "max_phase", "tier_rank", "n_contact_target", "resolution", "pdb"], ascending=[True, False, True, False, True, True])
    best["drug_rank"] = best.groupby("accession").cumcount()
    d = d.merge(best[["accession", "drug_chembl_id", "drug_rank"]], on=["accession", "drug_chembl_id"]).sort_values(["accession", "drug_rank", "copy_rank"])
    d = d.drop_duplicates(["accession", "pdb", "ligand"])           # one ligand copy can stand for two drugs (salt forms)
    seeds = {}
    for r in d.itertuples():
        seeds.setdefault(r.accession, []).append(dict(
            track="drug", pdb=r.pdb, ligand=r.ligand, chain=r.auth_chain, contacts=json.loads(r.auth_res), drug=r.drug_name if isinstance(r.drug_name, str) else r.drug_chembl_id,
            drug_chembl_id=r.drug_chembl_id, drug_phase=r.max_phase, drug_action=r.action_type, match=r.tier, resolution=r.resolution, method=r.method))
    names = pairs.drop_duplicates("accession").set_index("accession")[["target_name", "organism"]]
    n_drugs = d.groupby("accession").drug_chembl_id.nunique()
    n_appr = d[d.max_phase == 4].groupby("accession").drug_chembl_id.nunique()
    return seeds, names, n_drugs, n_appr


def dude_seeds():
    D = read_tsv(f"{OUT}/1_dude_seeds.tsv", text=("dude", "pdb", "accession", "ligand", "auth_chain", "label_chain", "status"))
    seeds = {}
    for r in D[D.status == "ok"].itertuples():
        s = [dict(track="DUD-E", dude=r.dude, pdb=r.pdb, ligand=r.ligand, chain=r.auth_chain, contacts=json.loads(r.contact_auth_res))]
        # other copies of the ligand in the entry, bound to a chain of the same entity
        st = read_structure(r.pdb)
        st.remove_hydrogens()
        model = st[0]
        ent = st.get_entity_of(model.get_subchain(r.label_chain))
        comp = r.ligand.split(":")[0]
        extra = []
        for ch in model:
            for res in ch:
                lig = f"{res.name}:{ch.name}:{res.seqid.num}"
                if res.name != comp or res.het_flag != "H" or lig == r.ligand:
                    continue
                la = residue_atoms(res)
                cont = {}
                for ch2 in model:
                    for x in ch2.get_polymer():
                        ra = residue_atoms(x)
                        if len(ra) and len(la) and float(np.sqrt(((ra[:, None] - la[None]) ** 2).sum(-1)).min()) <= CONTACT:
                            cont.setdefault((ch2.name, x.subchain), []).append(f"{x.seqid.num}{x.seqid.icode.strip()}")
                if not cont:
                    continue
                (cn, sub), own = max(cont.items(), key=lambda kv: (len(kv[1]), kv[0]))
                if st.get_entity_of(model.get_subchain(sub)) is not ent or len(own) < MIN_CONTACT:
                    continue
                total = sum(len(v) for v in cont.values())
                extra.append(((total - len(own)) / total, -len(own), lig, dict(track="DUD-E", dude=r.dude, pdb=r.pdb, ligand=lig, chain=cn, contacts=own)))
        s += [e[3] for e in sorted(extra, key=lambda e: e[:3])]
        seeds.setdefault(r.accession, []).extend(s)
    return seeds, D


def ligand_in_assembly(st, ligand, chain):
    """(one conformation?, polymer residues within CONTACT of the ligand copy on the seed's chain, on any other chain copy,
    assembly id). Counted in the first biological assembly of the entry that holds the ligand copy; chains made by
    symmetry operators are other chains. Without assembly record the deposited model is used."""
    comp, chn, num = ligand.split(":")
    model = st[0]
    lres = [x for ch in model if ch.name == chn for x in ch if x.name == comp and str(x.seqid.num) == num][0]
    one_pose = all(a.altloc == "\0" for a in lres) and all(a.occ >= 1 for a in lres)
    asm = next((a for a in st.assemblies if any(lres.subchain in g.subchains for g in a.generators)), None)
    m = gemmi.make_assembly(asm, model, gemmi.HowToNameCopiedChain.Dup) if asm is not None else model
    ns = gemmi.NeighborSearch(m, gemmi.UnitCell(), 6).populate()
    lig = [x for ch in m if ch.name == chn for x in ch if x.name == comp and str(x.seqid.num) == num][0]
    cont = {}
    for a in lig:
        for mk in ns.find_atoms(a.pos, "\0", radius=CONTACT):
            x = m[mk.chain_idx][mk.residue_idx]
            if x.entity_type == gemmi.EntityType.Polymer:
                cont.setdefault((m[mk.chain_idx].name == chain, mk.chain_idx), set()).add(f"{x.seqid.num}{x.seqid.icode.strip()}")
    owns = [k for k in cont if k[0]]
    own = max(owns, key=lambda k: (len(cont[k]), -k[1])) if owns else None
    return one_pose, (len(cont[own]) if own else 0), sum(len(v) for k, v in cont.items() if k != own), (asm.name if asm is not None else "")


def examine(acc, seed):
    """All checks of one seed. Returns the seed with pocket data and a verdict per check."""
    out = dict(seed)
    st = read_structure(seed["pdb"])
    st.remove_hydrogens()
    one_pose, a_own, a_other, asm = ligand_in_assembly(st, seed["ligand"], seed["chain"])
    out.update(assembly=asm, assembly_contacts_chain=a_own, assembly_contacts_other_chains=a_other)
    chk = dict(ligand=not kept_by_fpocket(seed["ligand"].split(":")[0]), one_pose=one_pose, single_chain=a_other == 0, pocket=False, size=False, on_target=False, wild_type=False, complete=False, pocket_one_chain=False)
    if not (chk["ligand"] and chk["one_pose"] and chk["single_chain"]):
        out.update(fpocket="not run", n_contact=len(seed["contacts"]), checks=chk, failed=",".join(k for k in ("ligand", "one_pose", "single_chain") if not chk[k]))
        return out
    pk = explicit_pocket(seed["pdb"], seed["ligand"])
    out["fpocket"] = pk["status"]
    chk["pocket"] = pk["status"] == "ok"
    if chk["pocket"]:
        poly = [r for r in pk["residues"] if is_polymer_residue(r[2])]
        comp = seed["ligand"].split(":")[0]
        het = sorted({r[2] for r in pk["residues"] if not is_polymer_residue(r[2]) and r[2] != comp})
        own = sorted({n for c, n, _ in poly if c == seed["chain"]}, key=rkey)
        other = sum(c != seed["chain"] for c, n, _ in poly)
        res, missing = polymer_residues(st, seed["chain"], own)
        unp = uniprot_positions(st, res, acc) if res else []
        mut = differs_from_uniprot(res, unp, acc)
        partial = [f"{r.name}{r.seqid.num}{r.seqid.icode.strip()}" for r in res
                   if len({a.name for a in r if a.name != "OXT"}) < NHEAVY.get(AA3.get(r.name, ""), 0)]
        cont = set(seed["contacts"])
        n = len(res)
        out.update(n_res=n, n_other_chain=other, other_chain_frac=round(other / (other + n), 2) if other + n else None,
                   on_ligand_frac=round(len(cont & set(own)) / len(cont), 2) if cont else None,
                   on_target_frac=round(1 - unp.count(None) / n, 2) if n else None, differs_from_uniprot=",".join(mut), incomplete_residues=",".join(partial), pocket_hetero=",".join(het),
                   volume=pk["volume"], drug_score=pk["drug_score"],
                   auth_res=json.dumps([f"{r.seqid.num}{r.seqid.icode.strip()}" for r in res]), uniprot_positions=json.dumps(unp))
        chk.update(size=n >= MIN_POCKET,
                   on_target=n > 0 and not missing and unp.count(None) == 0, wild_type=n > 0 and unp.count(None) == 0 and not mut, complete=n > 0 and not partial,
                   pocket_one_chain=n > 0 and other == 0)
    out["n_contact"] = len(seed["contacts"])
    out["checks"] = chk
    out["failed"] = ",".join(k for k, v in chk.items() if not v)
    return out


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    dseeds, names, n_drugs, n_appr = drug_seeds()
    useeds, D = dude_seeds()
    dude_of = D[D.status == "ok"].groupby("accession").dude.apply(lambda v: ",".join(sorted(v))).to_dict()
    accs = sorted(set(dseeds) | set(useeds))
    print(f"proteins with at least one seed: {len(accs)} (DUD-E track {len(useeds)}, drug track {len(dseeds)}, both {len(set(useeds) & set(dseeds))})", flush=True)
    order = {a: (useeds.get(a, []) + dseeds.get(a, []))[:MAX_SEEDS] for a in accs}

    def protein(a):          # seeds in order, until one passes every check
        done = []
        for i, seed in enumerate(order[a]):
            e = examine(a, seed)
            e.update(accession=a, seed_rank=i + 1)
            done.append(e)
            if all(e["checks"].values()):
                break
        return done

    with ThreadPoolExecutor(workers) as ex:          # proteins in parallel; the result does not depend on the order
        per_protein = dict(zip(accs, ex.map(protein, accs)))
    ref, tried = [], []
    for a in accs:
        tried += per_protein[a]
        last = per_protein[a][-1]
        e = last if all(last["checks"].values()) else None
        row = dict(accession=a, dude=dude_of.get(a, ""), in_drug_track=a in dseeds, n_seeds=len(useeds.get(a, [])) + len(dseeds.get(a, [])),
                   n_seeds_examined=sum(t["accession"] == a for t in tried), target_name=names.target_name.get(a, ""), organism=names.organism.get(a, ""),
                   n_drugs_with_structure=int(n_drugs.get(a, 0)), n_approved_drugs_with_structure=int(n_appr.get(a, 0)))
        if e is None:
            first = [t for t in tried if t["accession"] == a][0]
            row.update(status="no valid seed", note=f"first seed {first['pdb']} {first['ligand']}: fails {first['failed']}; all seeds: " + json.dumps(pd.Series([x for t in tried if t["accession"] == a for x in t["failed"].split(",")]).value_counts().to_dict()))
        else:
            flags = []
            if e["pocket_hetero"]:
                flags.append("hetero_in_pocket")
            row.update(status="ok", ref_track=e["track"], ref_pdb=e["pdb"], ref_chain=e["chain"], ref_ligand=e["ligand"], seed_rank=e["seed_rank"],
                       ref_drug=e.get("drug", ""), ref_drug_chembl_id=e.get("drug_chembl_id", ""), ref_drug_phase=e.get("drug_phase"), ref_drug_action=e.get("drug_action", ""),
                       match=e.get("match", ""), n_res=e["n_res"], n_contact=e["n_contact"], on_ligand_frac=e["on_ligand_frac"], on_target_frac=e["on_target_frac"],
                       other_chain_frac=e["other_chain_frac"], pocket_hetero=e["pocket_hetero"], fpocket_volume=e["volume"], fpocket_drug_score=e["drug_score"],
                       auth_res=e["auth_res"], uniprot_positions=e["uniprot_positions"], flags=",".join(flags),
                       note="" if e["seed_rank"] == 1 else "earlier seeds rejected: " + "; ".join(f"{t['pdb']} {t['ligand']} ({t['failed']})" for t in tried if t["accession"] == a and t["seed_rank"] < e["seed_rank"])[:600])
        ref.append(row)
    R = pd.DataFrame(ref)
    R.to_csv(f"{OUT}/4_reference.tsv", sep="\t", index=False)
    S = pd.DataFrame([{k: v for k, v in t.items() if k not in ("contacts", "checks")} for t in tried])
    first = ["accession", "seed_rank", "track", "dude", "pdb", "ligand", "chain", "failed", "assembly", "assembly_contacts_chain", "assembly_contacts_other_chains", "fpocket", "n_res", "n_contact", "on_ligand_frac", "on_target_frac", "other_chain_frac", "differs_from_uniprot", "incomplete_residues", "pocket_hetero"]
    for c in first:
        if c not in S:
            S[c] = None
    S[first + [c for c in S.columns if c not in first]].to_csv(f"{OUT}/4_seeds_examined.tsv", sep="\t", index=False)
    ok = R[R.status == "ok"]
    print(f"reference found for {len(ok)} of {len(R)} proteins; first seed accepted for {int((ok.seed_rank == 1).sum())}, a later seed for {int((ok.seed_rank > 1).sum())}")
    print(f"  flags: hetero_in_pocket {int(ok['flags'].str.contains('hetero_in_pocket').sum())}")
    print(f"  pocket residues: median {ok.n_res.median():.0f}, 5-95 % {ok.n_res.quantile(.05):.0f}-{ok.n_res.quantile(.95):.0f}, min {ok.n_res.min():.0f}, max {ok.n_res.max():.0f}")
    f1 = S[S.seed_rank == 1]
    print("  first seed, failed checks:", f1[f1.failed != ""].failed.value_counts().to_dict())
    for r in R[R.status != "ok"].itertuples():
        print(f"  no reference: {r.accession} {r.dude or r.target_name} ({r.n_seeds} seeds): {r.note}")


if __name__ == "__main__":
    main()
