"""Set 1, step 5: the final table of set 1 and the checksums of the structures it uses. Chooses nothing new.

Input : 02_same_protein_pockets/intermediate/4_conformations.tsv, structures/<pdb>.cif.gz
Output: 02_same_protein_pockets/same_protein_pockets.tsv, one row per pocket (the kept chains of step 4), sorted by target, cluster, PDB code:
          target            UniProt accession of the target
          pdb, label_chain, auth_chain     the chain (mmCIF label_asym_id and author chain name)
          auth_res          pocket residues in the author numbering of this entry, in the order of the reference
                            pocket (JSON list; null = residue not modelled)
          complete          True: every pocket residue modelled with all heavy atoms
          n_not_modelled, n_incomplete     pocket residues without coordinates / with missing side-chain atoms
          ligands           ligands in contact with the pocket (annotation only; none is required)
          is_reference      this pocket is the reference pocket of the target
          cluster           conformational cluster within the target at CUT (1 = largest)
          cluster_size      number of pockets in that cluster
          representative    True for the representative of the cluster
        02_same_protein_pockets/structures.sha256.tsv: pdb, sha256 and size of every structure file used by same_protein_pockets.tsv

CUT = 1.0 A was chosen by the author after inspection of the clusters at 0.5 and 1.0 A (docs/conformation_viewer).
"""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
import common  # noqa: E402

CUT = "1.0"                 # A: cut-off of the conformational clustering (column cluster_<CUT> of step 4)
HERE = f"{ROOT}/02_same_protein_pockets"

D = common.read_tsv(f"{HERE}/intermediate/4_conformations.tsv", text=("label_chain", "auth_chain", "same_as", "ligands", "auth_res"))
D = D[D.kept].rename(columns={f"cluster_{CUT}": "cluster", f"rep_{CUT}": "representative"})
D["cluster"] = D.cluster.astype(int)
D["n_incomplete"] = D.n_incomplete.astype(int)
D["cluster_size"] = D.groupby(["target", "cluster"]).pdb.transform("size")
cols = ["target", "pdb", "label_chain", "auth_chain", "auth_res", "complete", "n_not_modelled", "n_incomplete", "ligands",
        "is_reference", "cluster", "cluster_size", "representative"]
D = D.sort_values(["target", "cluster", "pdb", "label_chain"])[cols]

reps = D[D.representative]
assert len(reps) == D.groupby(["target", "cluster"]).ngroups, "not exactly one representative per cluster"
assert D.is_reference.sum() == D.target.nunique() and reps.is_reference.sum() == D.target.nunique(), "reference pocket missing or not a representative"
assert not D.duplicated(["target", "pdb", "label_chain"]).any()
D.to_csv(f"{HERE}/same_protein_pockets.tsv", sep="\t", index=False)

with open(f"{HERE}/structures.sha256.tsv", "w") as f:
    f.write("pdb\tsha256\tbytes\n")
    for pdb in sorted(D.pdb.unique()):
        p = f"{common.STRUCTURES}/{pdb.lower()}.cif.gz"
        f.write(f"{pdb}\t{common.sha256_file(p)}\t{os.path.getsize(p)}\n")

n = D.groupby("target").cluster.max()
print(f"same_protein_pockets.tsv: {len(D)} pockets in {D.pdb.nunique()} entries, {D.target.nunique()} targets; cut-off {CUT} A")
print(f"  clusters: {len(reps)} (per target min {n.min()}, median {int(n.median())}, max {n.max()}); "
      f"representatives: {int(reps.complete.sum())} complete, {int((~reps.complete).sum())} partial; single-member clusters: {int((reps.cluster_size == 1).sum())}")
print(f"  same_protein_pockets.tsv sha256 {common.sha256_file(f'{HERE}/same_protein_pockets.tsv')}")
print(f"structures.sha256.tsv: {D.pdb.nunique()} files")
