"""Same-ligand pockets, step 3: the pocket around every copy of the components of step 2, in every entry that holds one.

Input : 05_same_ligand_pockets/intermediate/2_component_entries.tsv, 1_components.tsv; the entries (downloaded into structures/)
Output: 05_same_ligand_pockets/intermediate/3_ligand_pockets.tsv, one row per ligand copy:
          pocket          <pdb>_<label chain of the protein>_<label chain of the ligand copy>
          pdb, comp, ligand_chain (label_asym_id of the copy), ligand_auth (author chain:number)
          label_chain, auth_chain, entity ('1ABC_1')       the protein chain that holds the pocket
          n_residues, n_contact (residues of the chain within 4.5 A of the copy), chain_share, complete, residues (author numbering), label_seq (JSON), pocket_seq
          status          'ok' or the first rule that fails (below)

Pocket of a ligand copy = the pocket definition of the benchmark (01_targets): fpocket's explicit pocket of that copy
(shared_code/fpocket_local.py), its residues on ONE protein chain: the chain with most residues within CONTACT (4.5 A)
of the copy. Rules, in this order:
  quality                  entry not X-ray / EM / neutron at <= 3.5 A (rule of the other stages)
  kept by fpocket          the component is on fpocket's list of hetero groups kept as part of the protein (as in
                           01_targets): fpocket would not remove it before computing the pocket
  ligand incomplete        fewer than MIN_LIGAND_OBSERVED of the heavy atoms of the component are modelled
  covalent                 the copy is covalently linked to another residue (struct_conn)
  no protein contact
  interface                the chain holds fewer than MIN_CHAIN_SHARE of all protein residues in contact with the copy
                           (other chains and symmetry mates included), or of the polymer residues of the fpocket pocket
  no fpocket pocket        fpocket returns no pocket for the copy
  small pocket             fewer than MIN_POCKET residues (10, as in 01_targets)
  modified residue         a pocket residue is not one of the 20 standard amino acids
  backbone incomplete      a pocket residue lacks N, CA, C or O
  mostly without side chains   more than half of the pocket residues lack side-chain atoms (rule of stage 2)
complete = True if every pocket residue has all its heavy atoms.
Usage: 3_ligand_pockets.py [processes]
"""
import json
import os
import sys
from multiprocessing import Pool
from multiprocessing.pool import ThreadPool

import gemmi
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
from common import AA3, CONTACT, NHEAVY, cif_path, quality_ok, read_structure  # noqa: E402
from fpocket_local import explicit_pocket, kept_by_fpocket  # noqa: E402

MIN_POCKET = 10
MIN_CHAIN_SHARE = 0.75
MIN_LIGAND_OBSERVED = 0.8
MAX_INCOMPLETE = 0.5
BACKBONE = {"N", "CA", "C", "O"}
METHOD = {"X-RAY DIFFRACTION": "X-ray", "ELECTRON MICROSCOPY": "EM", "NEUTRON DIFFRACTION": "Neutron"}
OUT = f"{ROOT}/05_same_ligand_pockets/intermediate"
HEAVY = {}


def process(job):
    pdb, comps = job
    try:
        st = read_structure(pdb, download=False)
        if st is None:
            return [dict(pdb=pdb, status="error: no structure file")]
        method = METHOD.get(st.info["_exptl.method"] if "_exptl.method" in st.info else "", "")
        if not quality_ok(method, st.resolution or None):
            return [dict(pdb=pdb, status="quality")]
        st.remove_hydrogens()
        model = st[0]
        ent_of = {s: e for e in st.entities for s in e.subchains}
        protein = {s for s, e in ent_of.items() if e.entity_type == gemmi.EntityType.Polymer and e.polymer_type in (gemmi.PolymerType.PeptideL, gemmi.PolymerType.PeptideD)}
        linked = set()
        for c in st.connections:
            if c.type == gemmi.ConnectionType.Covale:
                a, b = [(p.chain_name, str(p.res_id.seqid), p.res_id.name) for p in (c.partner1, c.partner2)]
                if a != b:
                    linked |= {a, b}
        ns = gemmi.NeighborSearch(model, st.cell, CONTACT + 0.5).populate(include_h=False)
        out = []
        for chain in model:
            for res in chain:
                if res.name not in comps or res.subchain in protein or res.entity_type != gemmi.EntityType.NonPolymer:
                    continue
                row = dict(pdb=pdb, comp=res.name, ligand_chain=res.subchain, ligand_auth=f"{chain.name}:{res.seqid.num}{res.seqid.icode.strip()}")
                if kept_by_fpocket(res.name):
                    out.append(dict(row, status="kept by fpocket"))
                    continue
                if len({a.name for a in res}) < MIN_LIGAND_OBSERVED * HEAVY[res.name]:
                    out.append(dict(row, status="ligand incomplete"))
                    continue
                if (chain.name, str(res.seqid), res.name) in linked:
                    out.append(dict(row, status="covalent"))
                    continue
                near = {}                      # (image, chain index, residue index) -> residue, for protein residues in contact
                for atom in res:
                    for m in ns.find_atoms(atom.pos, "\0", radius=CONTACT):
                        r = model[m.chain_idx][m.residue_idx]
                        if r.subchain in protein:
                            near[(m.image_idx, m.chain_idx, m.residue_idx)] = r
                if not near:
                    out.append(dict(row, status="no protein contact"))
                    continue
                per = {}
                for (img, ci, ri), r in near.items():
                    if img == 0:
                        per.setdefault((r.subchain, model[ci].name), []).append(r)
                if not per:
                    out.append(dict(row, status="interface"))
                    continue
                (sub, auth), contact = max(per.items(), key=lambda kv: (len(kv[1]), kv[0]))
                row.update(label_chain=sub, auth_chain=auth, entity=f"{pdb}_{ent_of[sub].name}", n_contact=len(contact), chain_share=round(len(contact) / len(near), 3))
                if row["chain_share"] < MIN_CHAIN_SHARE:
                    out.append(dict(row, status="interface"))
                    continue
                pk = explicit_pocket(pdb, f"{res.name}:{chain.name}:{res.seqid.num}")
                if pk["status"] != "ok":
                    out.append(dict(row, status="no fpocket pocket"))
                    continue
                poly = {(c, n) for c, n, name in pk["residues"] if gemmi.find_tabulated_residue(name).is_amino_acid() or gemmi.find_tabulated_residue(name).is_nucleic_acid()}
                own = {n for c, n in poly if c == auth}
                rs = [r for ch in model if ch.name == auth for r in ch if r.subchain == sub and f"{r.seqid.num}{r.seqid.icode.strip()}" in own]
                rs = sorted(rs, key=lambda r: r.label_seq)
                if len(rs) < MIN_CHAIN_SHARE * len(poly):
                    out.append(dict(row, n_residues=len(rs), status="interface"))
                    continue
                seq = "".join(AA3.get(r.name, "X") for r in rs)
                row.update(pocket=f"{pdb}_{sub}_{res.subchain}", n_residues=len(rs), residues=",".join(f"{r.seqid.num}{r.seqid.icode.strip()}" for r in rs),
                           label_seq=json.dumps([r.label_seq for r in rs]), pocket_seq=seq)
                names = [{a.name for a in r} - {"OXT"} for r in rs]
                incomplete = sum(len(n) < NHEAVY[c] for n, c in zip(names, seq) if c != "X")
                row["complete"] = incomplete == 0 and "X" not in seq
                if len(rs) < MIN_POCKET:
                    status = "small pocket"
                elif "X" in seq:
                    status = "modified residue"
                elif any(not BACKBONE <= n for n in names):
                    status = "backbone incomplete"
                elif incomplete > MAX_INCOMPLETE * len(rs):
                    status = "mostly without side chains"
                else:
                    status = "ok"
                out.append(dict(row, status=status))
        return out or [dict(pdb=pdb, status="component not found as a non-polymer")]
    except Exception as e:      # a broken entry does not stop the run; it is reported with its error
        return [dict(pdb=pdb, status=f"error: {type(e).__name__}: {e}"[:200])]


def main():
    E = pd.read_csv(f"{OUT}/2_component_entries.tsv", sep="\t", keep_default_na=False)
    C = pd.read_csv(f"{OUT}/1_components.tsv", sep="\t", keep_default_na=False)
    HEAVY.update(dict(zip(C.comp, C.n_heavy)))
    jobs = sorted((p, set(g.comp)) for p, g in E.groupby("pdb"))
    need = [p for p, _ in jobs if cif_path(p, download=False) is None]
    print(f"{len(jobs)} entries; {len(need)} to download from RCSB", flush=True)
    with ThreadPool(8) as tp:
        got = tp.map(cif_path, need)
    print(f"{sum(g is None for g in got)} could not be downloaded", flush=True)
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 8) as pool:
        rows = [r for res in pool.imap_unordered(process, jobs, chunksize=8) for r in res]
    cols = ["pocket", "pdb", "comp", "ligand_chain", "ligand_auth", "label_chain", "auth_chain", "entity", "n_residues", "n_contact", "chain_share", "complete", "residues", "label_seq", "pocket_seq", "status"]
    D = pd.DataFrame(rows).reindex(columns=cols).sort_values(["pdb", "ligand_chain"], na_position="first")
    assert not D.pocket.dropna().duplicated().any()
    D.to_csv(f"{OUT}/3_ligand_pockets.tsv", sep="\t", index=False)
    ok = D[D.status == "ok"]
    print(f"3_ligand_pockets.tsv: {len(D)} rows (ligand copies) in {D.pdb.nunique()} entries")
    print("  status:", D.status.str.slice(0, 40).value_counts().to_dict())
    print(f"  ok: {len(ok)} pockets in {ok.pdb.nunique()} entries, {ok.comp.nunique()} components; residues per pocket: median {int(ok.n_residues.median())}, "
          f"quartiles {int(ok.n_residues.quantile(.25))}-{int(ok.n_residues.quantile(.75))}, max {int(ok.n_residues.max())}; complete {int(ok.complete.sum())}")


if __name__ == "__main__":
    main()
