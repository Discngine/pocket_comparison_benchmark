"""Homolog pockets, step 1: PDB entities whose sequence is similar to each target. Chooses nothing else.

Input : 02_same_protein_pockets/intermediate/1_reference_pockets.tsv (accession, UniProt span of the reference
        construct), UniProt sequences
        cache/wwpdb/pdb_seqres.txt.gz   the sequences of all PDB chains (wwPDB, downloaded if absent)
        RCSB data API: the polymer entities of the hit entries (kept in cache/rcsb/homolog_entry_entities.json.gz)
Output: 04_homolog_pockets/intermediate/1_sequence_hits.tsv, one row per (target, entity):
          target, entity ('1ABC_1'), pdb, evalue, identity

Query: the UniProt sequence of the target between the first and the last residue of its reference construct
(unp_start .. unp_end), so that the search is centred on the part of the protein that holds the pocket.
Search: MMseqs2 (the program behind the RCSB sequence search), run locally against the unique protein sequences
of pdb_seqres, E-value <= EVALUE as in the original benchmark (clusters/02_getClusters.py), sensitivity 7.5, no
limit on the number of hits. (The RCSB web service returns at most 2,000 hits per query and was found to miss
further hits; it is not used.)
A hit chain is assigned to its polymer entity through the author chain names of the entities of its entry; a chain
whose sequence is not the sequence of that entity is left out (counted in the log).
Usage: 1_sequence_search.py [threads]
"""
import gzip
import json
import os
import shutil
import subprocess
import sys

import pandas as pd
import requests

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
from common import CACHE, RCSB_GRAPHQL, post_json, read_tsv, uniprot_sequence  # noqa: E402

EVALUE = 1e-30
SENSITIVITY = 7.5
SEQRES_URL = "https://files.wwpdb.org/pub/pdb/derived_data/pdb_seqres.txt.gz"
SEQRES = f"{CACHE}/wwpdb/pdb_seqres.txt.gz"
OUT = f"{ROOT}/04_homolog_pockets/intermediate"
WORK = f"{ROOT}/04_homolog_pockets/intermediate/mmseqs_search"     # sequences searched and the raw MMseqs2 result (hits.m8)
QUERY = """{ entries(entry_ids: %s) { rcsb_id polymer_entities { rcsb_id entity_poly { pdbx_seq_one_letter_code_can }
  rcsb_polymer_entity_container_identifiers { auth_asym_ids } } } }"""


def entry_entities(pdbs):
    """{pdb: [(entity id, sequence, [author chain names])]}, with a disk cache completed when entries are missing."""
    p = f"{CACHE}/rcsb/homolog_entry_entities.json.gz"
    have = json.load(gzip.open(p, "rt")) if os.path.exists(p) else {}
    missing = sorted(set(pdbs) - set(have))
    for i in range(0, len(missing), 200):
        part = missing[i:i + 200]
        have.update({x: [] for x in part})
        for e in post_json(RCSB_GRAPHQL, {"query": QUERY % json.dumps(part)})["data"]["entries"]:
            have[e["rcsb_id"]] = [(pe["rcsb_id"], ((pe.get("entity_poly") or {}).get("pdbx_seq_one_letter_code_can") or "").replace("\n", ""),
                                   pe["rcsb_polymer_entity_container_identifiers"]["auth_asym_ids"]) for pe in e["polymer_entities"] or []]
    if missing:
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with gzip.open(p + ".tmp", "wt") as f:
            json.dump(have, f)
        os.replace(p + ".tmp", p)
    return have


def main():
    threads = sys.argv[1] if len(sys.argv) > 1 else "8"
    if not os.path.exists(SEQRES):
        os.makedirs(os.path.dirname(SEQRES), exist_ok=True)
        with requests.get(SEQRES_URL, timeout=600) as r, open(SEQRES, "wb") as f:
            r.raise_for_status()
            f.write(r.content)
    seqs = {}
    with gzip.open(SEQRES, "rt") as f:
        for head in f:
            s = next(f).strip()
            if "mol:protein" in head:
                seqs.setdefault(s, []).append(head[1:].split()[0])
    seq_of, chains = list(seqs), list(seqs.values())
    shutil.rmtree(WORK, ignore_errors=True)
    os.makedirs(WORK)
    with open(f"{WORK}/db.fa", "w") as f:
        f.writelines(f">{i}\n{s}\n" for i, s in enumerate(seq_of))
    R = read_tsv(f"{ROOT}/02_same_protein_pockets/intermediate/1_reference_pockets.tsv", text=("auth_chain", "label_chain", "auth_res", "label_seq"))
    with open(f"{WORK}/query.fa", "w") as f:
        f.writelines(f">{r.accession}\n{uniprot_sequence(r.accession)[int(r.unp_start) - 1:int(r.unp_end)]}\n" for r in R.itertuples())
    subprocess.run(["mmseqs", "easy-search", f"{WORK}/query.fa", f"{WORK}/db.fa", f"{WORK}/hits.m8", f"{WORK}/tmp", "-e", str(EVALUE), "-s", str(SENSITIVITY),
                    "--max-seqs", "1000000", "--threads", threads, "--format-output", "query,target,evalue,fident", "-v", "1"], check=True)
    M = pd.read_csv(f"{WORK}/hits.m8", sep="\t", names=["target", "i", "evalue", "identity"])
    M = M.sort_values("evalue").drop_duplicates(["target", "i"])
    ents = entry_entities({c.split("_")[0].upper() for i in M.i.unique() for c in chains[i]})
    of_chain = {(pdb, c): (eid, s) for pdb, v in ents.items() for eid, s, cs in v for c in cs}
    rows, lost = {}, 0
    for m in M.itertuples():
        for c in chains[m.i]:
            pdb, ch = c.split("_", 1)
            eid, s = of_chain.get((pdb.upper(), ch), (None, None))
            if s != seq_of[m.i]:
                lost += 1
                continue
            rows[(m.target, eid)] = dict(target=m.target, entity=eid, pdb=pdb.upper(), evalue=m.evalue, identity=round(m.identity, 3))
    H = pd.DataFrame(rows.values()).sort_values(["target", "entity"])
    os.makedirs(OUT, exist_ok=True)
    H.to_csv(f"{OUT}/1_sequence_hits.tsv", sep="\t", index=False)
    shutil.rmtree(f"{WORK}/tmp", ignore_errors=True)
    n = H.groupby("target").size()
    print(f"pdb_seqres: {sum(map(len, chains))} protein chains, {len(seq_of)} unique sequences; {len(M)} (target, sequence) hits")
    print(f"1_sequence_hits.tsv: {len(H)} hits for {H.target.nunique()} targets; {H.entity.nunique()} entities in {H.pdb.nunique()} entries; hits per target min {n.min()}, median {int(n.median())}, max {n.max()}")
    print(f"  hit chains left out because their sequence is not that of an entity of the entry: {lost}")


if __name__ == "__main__":
    main()
