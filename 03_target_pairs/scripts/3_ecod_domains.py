"""Target pairs, step 3: the ECOD domain that holds the reference pocket of each target. Chooses nothing about pairs.

Input : cache/ecod/ecod.latest.domains.txt (ECOD domain list as downloaded; version in its header, sha256 beside it),
        02_same_protein_pockets/intermediate/1_reference_pockets.tsv, 2_same_protein_structures.tsv (pocket positions in
        the sequence numbering of every entity of the target) and 3_pockets_in_structures.tsv (the chains of the
        target that hold the reference pocket, with their author chain names)
Output: 03_target_pairs/intermediate/3_ecod_domains.tsv, one row per target:
          accession
          ecod_X, ecod_H, ecod_T     ECOD groups of the pocket domain: X 'possible homology', H 'homology', T 'topology'
          x_name, h_name, t_name
          coverage           fraction of the pocket residues inside that domain (in the structure it was read from)
          source             'reference': read from the reference chain; 'other structures': the reference entry is
                             not in this ECOD version, taken from the target's other entries; 'none': not in ECOD
          from_pdb           the entry it was read from
          n_entries          entries of the target found in ECOD
          n_agree            of those, entries whose pocket domain is in the same X group
          second_X           X group of a second domain holding >= 20 % of the pocket residues, if any

The X group ('possible homology', the broadest ECOD level below the architecture) is the level used for pairs.

Pocket domain of one chain: the ECOD domain whose residue ranges (seqid_range, mmCIF sequence numbering) contain the
largest number of pocket residues. Target without its reference entry in ECOD: the X group found in most of its
other entries (ties: lowest group id); it is read from the first such entry in PDB-code order.
"""
import json
import os
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
from common import read_tsv  # noqa: E402

ECOD = f"{ROOT}/cache/ecod/ecod.latest.domains.txt"   # http://prodata.swmed.edu/ecod-legacy/distributions/ecod.latest.domains.txt
SECOND = 0.2
OUT = f"{ROOT}/03_target_pairs/intermediate"


def ranges(s):
    out = []
    for part in s.split(","):
        a, b = part.split(":")[-1].rsplit("-", 1)
        out.append((int(a), int(b)))
    return out


def pocket_domains(doms, positions):
    """ECOD domains of one chain, each with the fraction of the pocket positions it contains; best first."""
    res = []
    for d in doms.itertuples():
        c = sum(any(lo <= p <= hi for lo, hi in ranges(d.seqid_range)) for p in positions) / len(positions)
        res.append((c, d))
    return sorted(res, key=lambda x: (-x[0], x[1].uid))


def main():
    R = read_tsv(f"{ROOT}/02_same_protein_pockets/intermediate/1_reference_pockets.tsv", text=("auth_chain", "label_chain", "auth_res", "label_seq"))
    S = read_tsv(f"{ROOT}/02_same_protein_pockets/intermediate/2_same_protein_structures.tsv", text=("chains", "label_seq"))
    S = S[S.status == "ok"].set_index(["target", "pdb", "entity"]).label_seq
    C = read_tsv(f"{ROOT}/02_same_protein_pockets/intermediate/3_pockets_in_structures.tsv", text=("label_chain", "auth_chain", "auth_res", "ligands", "pocket_seq"))
    C = C[C.status.isin(["ok", "ok, partial"])]          # chains of the target whose pocket is the reference pocket
    header = [ln.strip("# \n") for ln in open(ECOD) if ln.startswith("#")][:3]
    E = pd.read_csv(ECOD, sep="\t", skiprows=5, dtype=str, keep_default_na=False, usecols=["uid", "f_id", "pdb", "chain", "seqid_range", "x_name", "h_name", "t_name"])
    E["pdb"] = E.pdb.str.upper()
    E = E[E.pdb.isin(set(C.pdb) | set(R.ref_pdb))]
    f = E.f_id.str.split(".", expand=True)
    E["X"], E["H"], E["T"] = f[0], f[0] + "." + f[1], f[0] + "." + f[1] + "." + f[2]
    by = {k: g for k, g in E.groupby(["pdb", "chain"])}
    rows = []
    for r in R.itertuples():
        found = {}                                     # pdb -> ranked domains of its first chain that is in ECOD
        for s in C[C.target == r.accession].sort_values(["pdb", "auth_chain"]).itertuples():
            if (s.pdb, s.auth_chain) in by and s.pdb not in found:      # ECOD names chains as the authors do
                found[s.pdb] = pocket_domains(by[(s.pdb, s.auth_chain)], json.loads(S[(r.accession, s.pdb, s.entity)]))
        ref = pocket_domains(by[(r.ref_pdb, r.auth_chain)], json.loads(r.label_seq)) if (r.ref_pdb, r.auth_chain) in by else None
        found = {p: d for p, d in found.items() if d[0][0] > 0}
        votes = pd.Series([d[0][1].X for d in found.values()]).value_counts() if found else pd.Series(dtype=int)
        if ref and ref[0][0] > 0:
            source, pdb, dom = "reference", r.ref_pdb, ref
        elif len(votes):
            h = sorted(votes[votes == votes.max()].index)[0]
            pdb = sorted(p for p, d in found.items() if d[0][1].X == h)[0]
            source, dom = "other structures", found[pdb]
        else:
            rows.append(dict(accession=r.accession, source="none", n_entries=0))
            continue
        c, d = dom[0]
        second = [x[1].X for x in dom[1:] if x[0] >= SECOND and x[1].X != d.X]
        rows.append(dict(accession=r.accession, ecod_X=d.X, ecod_H=d.H, ecod_T=d.T, x_name=d.x_name, h_name=d.h_name, t_name=d.t_name, coverage=round(c, 2),
                         source=source, from_pdb=pdb, n_entries=len(found), n_agree=int(votes.get(d.X, 0)), second_X=second[0] if second else ""))
    D = pd.DataFrame(rows)
    D.to_csv(f"{OUT}/3_ecod_domains.tsv", sep="\t", index=False)
    ok = D[D.source != "none"]
    print("ECOD: " + "; ".join(header[1:]))
    print(f"3_ecod_domains.tsv: {len(D)} targets; source {D.source.value_counts().to_dict()}; not in ECOD: {' '.join(D[D.source == 'none'].accession)}")
    print(f"  groups: {ok.ecod_X.nunique()} X, {ok.ecod_H.nunique()} H, {ok.ecod_T.nunique()} T; largest X: " + ", ".join(f"{h} {ok[ok.ecod_X == h].x_name.iloc[0][:28]} ({n})" for h, n in ok.ecod_X.value_counts().head(6).items()))
    print(f"  coverage of the pocket by its domain: median {ok.coverage.median()}, below 0.7 in {int((ok.coverage < 0.7).sum())} targets; a second domain with >= {SECOND:.0%}: {int((ok.second_X != '').sum())}")
    print(f"  targets whose other entries disagree on the X group: {int((ok.n_agree < ok.n_entries).sum())}")


if __name__ == "__main__":
    main()
