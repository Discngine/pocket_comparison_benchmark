"""Set 1, step 3: the pocket residues in the coordinates of every same-protein structure.

Input : 02_same_protein_pockets/intermediate/2_same_protein_structures.tsv (rows with status ok), the mmCIF files (structures/,
        downloaded from RCSB when missing)
Output: 02_same_protein_pockets/intermediate/3_pockets_in_structures.tsv, one row per (target, PDB entry, chain of the entity):
          target, pdb, entity, label_chain, auth_chain
          status          used in set 1:
                          'ok'                     every pocket residue is modelled with all its heavy atoms
                          'ok, partial'            usable, but n_not_modelled pocket residues have no coordinates
                                                   (unmodelled loop) and / or n_incomplete lack side-chain atoms
                          not used:
                          'residues not modelled'  more than 20 % of the pocket residues have no coordinates
                          'backbone incomplete'    a modelled pocket residue lacks N, CA, C or O (e.g. CA-only model)
                          'mostly without side chains'  more than half of the modelled pocket residues are incomplete
                          'modified residue'       a pocket residue is not one of the 20 standard amino acids
                          'pocket differs'         n_pocket_diff modelled residues differ from the reference
                                                   pocket (mutant, isoform): not the same pocket
                          'error: ...'             the entry could not be read
          n_not_modelled, n_incomplete
          pocket_seq      amino acids found in the coordinates, in the order of the reference pocket ('-' = not modelled)
          n_pocket_diff   how many differ from the reference pocket (0 = identical pocket)
          auth_res        the pocket residues in the author numbering of this entry (null = not modelled)
          ligands         ligands of the entry in contact (4.5 A) with >= 3 pocket residues of this chain, as
                          'CODE:n residues' (information only; no ligand is required)
        02_same_protein_pockets/intermediate/3_pocket_ca.npz   CA coordinates of the pocket residues of every 'ok' row,
                          key '<target>|<pdb>|<label_chain>'; NaN for a residue that is not modelled (for step 4)

Every chain of the entity is a row: nothing is chosen here. The pocket residues are the positions of step 2
(label_seq_id of the entity). A residue is complete when it has all its heavy atoms (alternate conformations
count once), as for the reference structures; set 1 also admits pockets with a few unmodelled residues or missing
side chains, marked 'ok, partial', so that they can be left out again. Model 1 of the entry.
Usage: 3_pockets_in_structures.py [processes]
"""
import json
import os
import sys
from multiprocessing import Pool
from multiprocessing.pool import ThreadPool

import gemmi
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")   # shared code
from common import AA3, CONTACT, NHEAVY, cif_path, ligands_of, min_dist, read_structure, residue_atoms  # noqa: E402

OUT = f"{ROOT}/02_same_protein_pockets/intermediate"
MAX_NOT_MODELLED = 0.2      # at most this fraction of the pocket residues without coordinates
MAX_INCOMPLETE = 0.5        # at most this fraction of the modelled pocket residues with missing side-chain atoms
BACKBONE = {"N", "CA", "C", "O"}
USED = ("ok", "ok, partial")
REF = {}


def process(job):
    pdb, items = job          # items: (target, entity, [label_seq], reference pocket sequence)
    try:
        st = read_structure(pdb, download=False)
        if st is None:
            return [dict(target=t, pdb=pdb, entity=e, status="error: no structure file") for t, e, _, _ in items]
        st.remove_hydrogens()
        model = st[0]
        ligs = ligands_of(model, st)
        out = []
        for target, entity, lseq, ref_seq in items:
            want = {s: i for i, s in enumerate(lseq)}
            for chain in model:
                for sub in chain.subchains():
                    ent = st.get_entity_of(sub)
                    if ent is None or ent.entity_type != gemmi.EntityType.Polymer or ent.name != entity.split("_")[1]:
                        continue
                    row = dict(target=target, pdb=pdb, entity=entity, label_chain=sub.subchain_id(), auth_chain=chain.name)
                    found = [None] * len(lseq)
                    for res in sub:
                        i = want.get(res.label_seq)
                        if i is not None and found[i] is None:
                            found[i] = res
                    present = [r for r in found if r is not None]
                    missing = len(found) - len(present)
                    row["n_not_modelled"] = missing
                    if missing > MAX_NOT_MODELLED * len(found):
                        out.append(dict(row, status="residues not modelled"))
                        continue
                    seq = "".join("-" if r is None else AA3.get(r.name, "X") for r in found)
                    row.update(pocket_seq=seq, n_pocket_diff=sum(a != b for a, b in zip(seq, ref_seq) if a != "-"),
                               auth_res=json.dumps([None if r is None else f"{r.seqid.num}{r.seqid.icode.strip()}" for r in found]))
                    if "X" in seq:
                        out.append(dict(row, status="modified residue"))
                        continue
                    names = [{a.name for a in r} for r in present]
                    letters = [c for c in seq if c != "-"]
                    incomplete = sum(len(n - {"OXT"}) < NHEAVY[c] for n, c in zip(names, letters))
                    row["n_incomplete"] = incomplete
                    if any(not BACKBONE <= n for n in names):
                        out.append(dict(row, status="backbone incomplete"))
                        continue
                    if incomplete > MAX_INCOMPLETE * len(present):
                        out.append(dict(row, status="mostly without side chains"))
                        continue
                    if row["n_pocket_diff"]:
                        out.append(dict(row, status="pocket differs"))
                        continue
                    atoms = [residue_atoms(r) for r in present]
                    cen = np.concatenate(atoms).mean(0)
                    cont = []
                    for lid, lname, la in ligs:
                        if lname == "PEPTIDE" and lid.split(":")[2] == sub.subchain_id():
                            continue
                        if np.linalg.norm(la.mean(0) - cen) > 60:
                            continue
                        n = sum(min_dist(ra, la) <= CONTACT for ra in atoms)
                        if n >= 3:
                            cont.append((n, lname))
                    row["ligands"] = ",".join(f"{c}:{n}" for n, c in sorted(cont, reverse=True)[:6])
                    out.append(dict(row, status="ok" if not missing and not incomplete else "ok, partial",
                                    ca=np.array([[np.nan] * 3 if r is None else r.find_atom("CA", "*").pos.tolist() for r in found], dtype=np.float32)))
        return out
    except Exception as e:      # a broken entry does not stop the run; it is reported with its error
        return [dict(target=t, pdb=pdb, entity=en, status=f"error: {type(e).__name__}: {e}"[:200]) for t, en, _, _ in items]


def main():
    H = pd.read_csv(f"{OUT}/2_same_protein_structures.tsv", sep="\t", dtype={"chains": str}, keep_default_na=False)
    H = H[H.status == "ok"]
    ref = pd.read_csv(f"{OUT}/1_reference_pockets.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("accession").pocket_seq
    jobs = {}
    for r in H.itertuples():
        jobs.setdefault(r.pdb, []).append((r.target, r.entity, json.loads(r.label_seq), ref[r.target]))
    jobs = sorted(jobs.items())
    need = [p for p, _ in jobs if cif_path(p, download=False) is None]
    print(f"{len(jobs)} entries; {len(need)} to download from RCSB", flush=True)
    with ThreadPool(8) as tp:
        got = tp.map(cif_path, need)
    print(f"{sum(g is None for g in got)} could not be downloaded", flush=True)
    rows = []
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 16) as pool:
        for i, res in enumerate(pool.imap_unordered(process, jobs, chunksize=4)):
            rows.extend(res)
            if i % 2000 == 0:
                print(i, len(jobs), flush=True)
    df = pd.DataFrame(rows).sort_values(["target", "pdb", "label_chain"], na_position="first").reset_index(drop=True)
    np.savez_compressed(f"{OUT}/3_pocket_ca.npz", **{f"{r.target}|{r.pdb}|{r.label_chain}": r.ca for r in df[df.status.isin(USED)].itertuples()})
    cols = ["target", "pdb", "entity", "label_chain", "auth_chain", "status", "n_not_modelled", "n_incomplete", "pocket_seq", "n_pocket_diff", "auth_res", "ligands"]
    df[cols].to_csv(f"{OUT}/3_pockets_in_structures.tsv", sep="\t", index=False)
    ok = df[df.status.isin(USED)]
    print(f"3_pockets_in_structures.tsv: {len(df)} chains in {df.pdb.nunique()} entries")
    print("  status:", df.status.str.slice(0, 30).value_counts().to_dict())
    print(f"  used (ok + ok, partial): {len(ok)} chains, {ok.pdb.nunique()} entries")
    per = ok.groupby("target").pdb.nunique().reindex(sorted(set(H.target)), fill_value=0)
    print(f"  entries with a usable pocket, per target: min {per.min()}, median {per.median():.0f}, max {per.max()}; targets with < 5: {int((per < 5).sum())}")


if __name__ == "__main__":
    main()
