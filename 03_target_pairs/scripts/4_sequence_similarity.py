"""Target pairs, step 4: sequence similarity between every pair of targets. Chooses nothing else.

Input : 01_targets/reference_set.tsv (the accessions), UniProt sequences (cache/uniprot/sequence/)
Output: 03_target_pairs/intermediate/4_sequence_similarity.tsv, one row per unordered pair of targets (a < b):
          a, b               UniProt accessions
          len_a, len_b       sequence lengths
          score              Smith-Waterman score of the best local alignment (BLOSUM62, gap open 11, extension 1)
          bits               bit score = (LAMBDA * score - ln K) / ln 2
          evalue             expected number of alignments with at least this score when the shorter of the two
                             sequences is searched against a database of DB_RESIDUES residues:
                             min(len_a, len_b) * DB_RESIDUES * 2^-bits
          identity           identical positions / aligned columns of that alignment
          aligned            aligned columns
          sequence_related   True if evalue <= EVALUE

LAMBDA and K are the Karlin-Altschul parameters of gapped alignments with BLOSUM62 and gap costs 11 / 1, as used by
BLAST. DB_RESIDUES is fixed (about the size of UniProtKB/Swiss-Prot) so that the E-value does not depend on the
number of targets. No low-complexity masking and no composition adjustment.
"""
import itertools
import math
import os
import sys

import pandas as pd
import parasail

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, f"{ROOT}/shared_code")
from common import read_tsv, uniprot_sequence  # noqa: E402

EVALUE = 1e-3
LAMBDA, K = 0.267, 0.041
DB_RESIDUES = 2.0e8
OUT = f"{ROOT}/03_target_pairs/intermediate"


def main():
    accs = sorted(read_tsv(f"{ROOT}/01_targets/reference_set.tsv").accession.unique())
    seq = {a: uniprot_sequence(a) for a in accs}
    assert all(seq.values()), [a for a in accs if not seq[a]]
    rows = []
    for a, b in itertools.combinations(accs, 2):
        r = parasail.sw_stats_striped_sat(seq[a], seq[b], 11, 1, parasail.blosum62)
        bits = (LAMBDA * r.score - math.log(K)) / math.log(2)
        e = min(len(seq[a]), len(seq[b])) * DB_RESIDUES * 2 ** -bits
        rows.append(dict(a=a, b=b, len_a=len(seq[a]), len_b=len(seq[b]), score=r.score, bits=round(bits, 1), evalue=float(f"{e:.3g}"),
                         identity=round(r.matches / r.length, 3), aligned=r.length, sequence_related=e <= EVALUE))
    D = pd.DataFrame(rows)
    D.to_csv(f"{OUT}/4_sequence_similarity.tsv", sep="\t", index=False)
    print(f"4_sequence_similarity.tsv: {len(D)} pairs of {len(accs)} targets; sequence-related (E <= {EVALUE:g}): {int(D.sequence_related.sum())}")
    print("  pairs by E-value: " + ", ".join(f"{lab} {int(((D.evalue > lo) & (D.evalue <= hi)).sum())}" for lab, lo, hi in
                                             [("<= 1e-30", -1, 1e-30), ("1e-30 to 1e-10", 1e-30, 1e-10), ("1e-10 to 1e-3", 1e-10, 1e-3), ("1e-3 to 1", 1e-3, 1), ("> 1", 1, float("inf"))]))


if __name__ == "__main__":
    main()
