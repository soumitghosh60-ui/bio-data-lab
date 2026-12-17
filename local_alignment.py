"""
Local alignment — Smith-Waterman, from scratch.

Day 13 built Needleman-Wunsch, which aligns two sequences end to end.
That is the right question when the sequences are relatives over their
whole length. Often it is the wrong question: two proteins may share
one conserved domain and nothing else, and forcing their unrelated
flanks into the alignment buries the signal under gap penalties.

Smith & Waterman (1981) changed exactly two things:

    1. No cell in the score table may go below zero. A bad stretch
       can always be abandoned and a fresh alignment started.
    2. Traceback starts at the highest cell anywhere in the table,
       not the bottom-right corner, and stops when it reaches zero.

The result is the best-matching *region* of the two sequences,
wherever it sits. This is the idea BLAST approximates at database
scale: find the local match first, then ask whether it is real.

Scoring is the same stated choice as Day 13 (match +2, mismatch -1,
gap -2) so the two days' numbers stay comparable. Real protein work
uses BLOSUM62; the mechanics are identical.

Three comparisons:
    1. Sample (simulated) data: two 140-residue proteins with
       unrelated flanks and one shared 30-residue domain, planted at
       different positions and mutated independently. Global
       alignment should dilute it; local alignment should find it.
    2. Human vs bovine insulin A chain (real sequences, Day 13):
       when two sequences are homologous end to end, the best local
       alignment *is* the global one. Local alignment loses nothing.
    3. A shuffled control, 200 times: same amino acids, destroyed
       order. Local alignment gets to pick its favourite region, so
       the null score is higher than Day 13's global null — which is
       exactly why the control has to be run, not assumed.

No external packages — plain Python. The global aligner is imported
from Day 13's sequence_alignment.py.
"""

import random
import statistics

from sequence_alignment import (
    BOVINE_INSULIN_A,
    HUMAN_INSULIN_A,
    needleman_wunsch,
)

MATCH, MISMATCH, GAP = 2, -1, -2
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"


def smith_waterman(a: str, b: str,
                   match: int = MATCH, mismatch: int = MISMATCH,
                   gap: int = GAP) -> dict:
    """Best local alignment of a and b. Returns score, aligned
    strings, and the 1-based inclusive coordinates of the region in
    each sequence. Ties in traceback prefer diagonal, then up, then
    left — the same convention as Day 13."""
    n, m = len(a), len(b)
    # score[i][j] = best score of a local alignment ending at
    # a[i-1], b[j-1]. The max(..., 0) is the whole Smith-Waterman
    # idea: starting over is always allowed.
    score = [[0] * (m + 1) for _ in range(n + 1)]
    best_i = best_j = best_score = 0
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            diag = score[i - 1][j - 1] + (match if a[i - 1] == b[j - 1]
                                          else mismatch)
            score[i][j] = max(0, diag,
                              score[i - 1][j] + gap,   # gap in b
                              score[i][j - 1] + gap)   # gap in a
            if score[i][j] > best_score:
                best_i, best_j, best_score = i, j, score[i][j]

    # Traceback from the best cell until the score runs out.
    aligned_a, aligned_b = [], []
    i, j = best_i, best_j
    while i > 0 and j > 0 and score[i][j] > 0:
        step = match if a[i - 1] == b[j - 1] else mismatch
        if score[i][j] == score[i - 1][j - 1] + step:
            aligned_a.append(a[i - 1])
            aligned_b.append(b[j - 1])
            i, j = i - 1, j - 1
        elif score[i][j] == score[i - 1][j] + gap:
            aligned_a.append(a[i - 1])
            aligned_b.append("-")
            i -= 1
        else:
            aligned_a.append("-")
            aligned_b.append(b[j - 1])
            j -= 1
    aligned_a = "".join(reversed(aligned_a))
    aligned_b = "".join(reversed(aligned_b))

    # Invariants: the ungapped strings must be the claimed regions of
    # the originals, and the columns must sum to the table's best.
    assert aligned_a.replace("-", "") == a[i:best_i]
    assert aligned_b.replace("-", "") == b[j:best_j]
    column_score = sum(
        gap if "-" in (x, y) else match if x == y else mismatch
        for x, y in zip(aligned_a, aligned_b))
    assert column_score == best_score

    identities = sum(1 for x, y in zip(aligned_a, aligned_b) if x == y)
    return {
        "score": best_score,
        "aligned_a": aligned_a,
        "aligned_b": aligned_b,
        "length": len(aligned_a),
        "identities": identities,
        "identity_pct": round(100.0 * identities / len(aligned_a), 1)
        if aligned_a else 0.0,
        "a_start": i + 1, "a_end": best_i,
        "b_start": j + 1, "b_end": best_j,
    }


def show(title: str, result: dict) -> None:
    print(f"\n{title}")
    print(f"  A[{result['a_start']}..{result['a_end']}]  "
          f"{result['aligned_a']}")
    mid = "".join("|" if x == y else " " if "-" in (x, y) else "*"
                  for x, y in zip(result["aligned_a"],
                                  result["aligned_b"]))
    print(f"  {' ' * (len(str(result['a_start'])) + len(str(result['a_end'])) + 7)}{mid}")
    print(f"  B[{result['b_start']}..{result['b_end']}]  "
          f"{result['aligned_b']}")
    print(f"  score {result['score']}  |  identity "
          f"{result['identities']}/{result['length']} "
          f"({result['identity_pct']}%)")


def mutate(rng: random.Random, sequence: str, rate: float) -> str:
    """Copy a sequence, replacing each residue with a random one
    with probability `rate` (a replacement can land on the same
    residue, so realised identity is a little above 1 - rate)."""
    return "".join(
        rng.choice(AMINO_ACIDS) if rng.random() < rate else residue
        for residue in sequence)


def random_protein(rng: random.Random, length: int) -> str:
    return "".join(rng.choice(AMINO_ACIDS) for _ in range(length))


if __name__ == "__main__":
    # Sanity: a sequence against itself is its own best local match,
    # spanning the whole length at full score.
    self_aln = smith_waterman(HUMAN_INSULIN_A, HUMAN_INSULIN_A)
    assert self_aln["score"] == MATCH * len(HUMAN_INSULIN_A)
    assert (self_aln["a_start"], self_aln["a_end"]) == (1, 21)
    print(f"Self-alignment check: score {self_aln['score']} "
          f"= {MATCH} x {len(HUMAN_INSULIN_A)} residues, "
          f"region A[{self_aln['a_start']}..{self_aln['a_end']}]")

    # 1. Sample data: unrelated flanks, one shared domain. The
    # planted positions are recorded but never given to the aligner.
    rng = random.Random(16)
    ancestor_domain = random_protein(rng, 30)
    domain_a = mutate(rng, ancestor_domain, 0.15)
    domain_b = mutate(rng, ancestor_domain, 0.15)
    protein_a = (random_protein(rng, 40) + domain_a
                 + random_protein(rng, 70))          # domain at 41..70
    protein_b = (random_protein(rng, 85) + domain_b
                 + random_protein(rng, 25))          # domain at 86..115
    assert len(protein_a) == len(protein_b) == 140
    print("\n1. Shared domain in unrelated proteins (sample data, "
          "seed 16)")
    print("   planted domain: A[41..70] and B[86..115], each mutated "
          "15% from a common ancestor")

    global_aln = needleman_wunsch(protein_a, protein_b)
    print(f"   global (Needleman-Wunsch): score {global_aln['score']}, "
          f"identity {global_aln['identities']}/{global_aln['length']} "
          f"({global_aln['identity_pct']}%), "
          f"gaps {global_aln['gaps']} — the domain is diluted by "
          f"110 residues of unrelated flank")

    local_aln = smith_waterman(protein_a, protein_b)
    show("   local (Smith-Waterman):", local_aln)
    overlap_a = max(0, min(local_aln["a_end"], 70)
                    - max(local_aln["a_start"], 41) + 1)
    overlap_b = max(0, min(local_aln["b_end"], 115)
                    - max(local_aln["b_start"], 86) + 1)
    print(f"   recovered region overlaps the planted domain by "
          f"{overlap_a}/30 residues in A and {overlap_b}/30 in B — "
          f"found blind, at different positions in each protein")

    # 2. Real relatives: homologous end to end, so local == global.
    local_insulin = smith_waterman(HUMAN_INSULIN_A, BOVINE_INSULIN_A)
    global_insulin = needleman_wunsch(HUMAN_INSULIN_A, BOVINE_INSULIN_A)
    show("2. Human vs bovine insulin A chain (real sequences)",
         local_insulin)
    print(f"   global score was {global_insulin['score']} over the "
          f"full {global_insulin['length']} residues; local chooses "
          f"the same region, so nothing is lost by asking the "
          f"local question")

    # 3. Shuffled control: local alignment cherry-picks its best
    # region, so even nonsense earns a positive score. How much?
    shuffle_scores = []
    for _ in range(200):
        trial = list(protein_b)
        rng.shuffle(trial)
        shuffle_scores.append(
            smith_waterman(protein_a, "".join(trial))["score"])
    mean, sd = statistics.mean(shuffle_scores), statistics.stdev(
        shuffle_scores)
    print(f"\n3. Shuffled control (protein B shuffled, 200 times)")
    print(f"   mean best-local score {mean:.2f} (SD {sd:.2f}), "
          f"best of 200 = {max(shuffle_scores)}")
    print(f"   the real domain scores {local_aln['score']} — "
          f"{(local_aln['score'] - mean) / sd:.1f} SD above that null. "
          f"Cherry-picking inflates the null, and the domain still "
          f"clears it by a wide margin")
