"""Target pairs, step 5: for two targets of the same ECOD group, are the two reference pockets the same site?

Input : 03_target_pairs/intermediate/3_ecod_domains.tsv, 02_same_protein_pockets/intermediate/1_reference_pockets.tsv,
        structures/<pdb>.cif.gz of the reference structures
Output: 03_target_pairs/intermediate/5_site_correspondence.tsv, one row per unordered pair of targets (a < b) that
        share an ECOD X group (main or second group of the pocket):
          a, b
          tm_a, tm_b         TM-score of the superposition of the two pocket regions, normalised by the length of
                             the region of a / of b
          aligned, rmsd      aligned residues and their RMSD (US-align)
          frac_a             fraction of the pocket residues of a with a pocket residue of b within DIST (CA-CA)
          frac_b             the same for the pocket residues of b
          same_site          True if frac_a >= FRAC and frac_b >= FRAC
        03_target_pairs/intermediate/5_superpositions.npz: 'pairs' ('<a>|<b>') and 'rot', 12 numbers per pair:
          translation t (3) and rotation u (3 x 3, row by row); x' = t + u . x moves the reference structure of a
          (coordinates of its PDB entry) onto that of b

Superposition: US-align, default options, on the CA atoms of the pocket region of each reference chain: the polymer
residues of the pocket chain with a CA within REGION of a pocket CA. The whole chain is not used, because in a chain
of several domains the aligner can superpose another domain than the one holding the pocket. The rotation is applied
to the pocket CA atoms of a.
Usage: 5_site_correspondence.py [processes]
"""
import itertools
import json
import os
import subprocess
import sys
import tempfile
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
from common import read_structure, read_tsv  # noqa: E402

USALIGN = f"{ROOT}/.pixi/envs/default/bin/USalign"
DIST, FRAC = 4.0, 0.5
REGION = 20.0       # A: the part of the chain that is superposed: residues with CA within this distance of a pocket CA
OUT = f"{ROOT}/03_target_pairs/intermediate"
TMP = tempfile.mkdtemp(prefix="site_")
POCKET = {}        # accession -> CA coordinates of the pocket residues (filled before the worker processes start)


def write_chain(acc, pdb, chain, pocket):
    """CA atoms of the region around the pocket of one author chain as a PDB file (renumbered from 1); returns the
    pocket CA coordinates."""
    st = read_structure(pdb)
    want, found, cas = set(pocket), {}, []
    for ch in st[0]:
        if ch.name != chain:
            continue
        for r in ch.get_polymer():
            ca = r.find_atom("CA", "*")
            if ca is None:
                continue
            cas.append((r.name[:3], [ca.pos.x, ca.pos.y, ca.pos.z]))
            k = f"{r.seqid.num}{r.seqid.icode.strip()}"
            if k in want and k not in found:
                found[k] = cas[-1][1]
    assert len(found) == len(pocket), (acc, pdb, chain, len(found), len(pocket))
    near = cdist(np.array([c for _, c in cas]), np.array(list(found.values()))).min(1) <= REGION
    lines = ["ATOM  %5d  CA  %3s A%4d    %8.3f%8.3f%8.3f  1.00  0.00           C" % (i + 1, n, i + 1, *c)
             for i, (n, c) in enumerate(x for x, keep in zip(cas, near) if keep)]
    with open(f"{TMP}/{acc}.pdb", "w") as f:
        f.write("\n".join(lines) + "\nTER\nEND\n")
    return np.array([found[k] for k in pocket])


def pair(ab):
    a, b = ab
    mat = f"{TMP}/{a}_{b}.mat"
    out = subprocess.run([USALIGN, f"{TMP}/{a}.pdb", f"{TMP}/{b}.pdb", "-m", mat, "-outfmt", "2"], capture_output=True, text=True, check=True).stdout
    v = [ln for ln in out.splitlines() if not ln.startswith("#")][0].split("\t")
    rows = [ln.split() for ln in open(mat).read().splitlines()[2:5]]
    t, u = np.array([float(r[1]) for r in rows]), np.array([[float(x) for x in r[2:5]] for r in rows])
    os.remove(mat)
    d = cdist(POCKET[a] @ u.T + t, POCKET[b])
    fa, fb = float((d.min(1) <= DIST).mean()), float((d.min(0) <= DIST).mean())
    return dict(a=a, b=b, tm_a=float(v[2]), tm_b=float(v[3]), aligned=int(v[10]), rmsd=float(v[4]), frac_a=round(fa, 3), frac_b=round(fb, 3), same_site=fa >= FRAC and fb >= FRAC,
                rot=[round(float(x), 6) for x in np.concatenate([t, u.ravel()])])


def main():
    E = read_tsv(f"{OUT}/3_ecod_domains.tsv", text=("ecod_X", "ecod_H", "ecod_T", "second_X")).set_index("accession")
    R = read_tsv(f"{ROOT}/02_same_protein_pockets/intermediate/1_reference_pockets.tsv", text=("auth_chain", "label_chain", "auth_res", "label_seq"))
    groups = {a: {x for x in (E.ecod_X[a], E.second_X[a]) if isinstance(x, str) and x} for a in E.index}
    pairs = [(a, b) for a, b in itertools.combinations(sorted(E.index), 2) if groups[a] & groups[b]]
    need = {x for p in pairs for x in p}
    for r in R[R.accession.isin(need)].itertuples():
        POCKET[r.accession] = write_chain(r.accession, r.ref_pdb, r.auth_chain, json.loads(r.auth_res))
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 8) as pool:
        D = pd.DataFrame(pool.map(pair, pairs, chunksize=10))
    np.savez_compressed(f"{OUT}/5_superpositions.npz", pairs=np.array([f"{a}|{b}" for a, b in zip(D.a, D.b)]), rot=np.array(D.pop("rot").tolist()))
    D.to_csv(f"{OUT}/5_site_correspondence.tsv", sep="\t", index=False)
    lo = D[["frac_a", "frac_b"]].min(axis=1)
    print(f"5_site_correspondence.tsv: {len(D)} pairs in the same ECOD X group ({len(need)} targets); same site: {int(D.same_site.sum())}, other site: {int((~D.same_site).sum())}")
    print("  pairs by the smaller of the two fractions: " + ", ".join(f"{a:.1f}-{b:.1f}: {int(((lo >= a) & (lo < b + (b == 1.0))).sum())}" for a, b in [(0, .1), (.1, .3), (.3, .5), (.5, .7), (.7, .9), (.9, 1.0)]))
    print(f"  TM-score (larger of the two): median {D[['tm_a', 'tm_b']].max(axis=1).median():.2f}, below 0.5 in {int((D[['tm_a', 'tm_b']].max(axis=1) < 0.5).sum())} pairs")


if __name__ == "__main__":
    main()
