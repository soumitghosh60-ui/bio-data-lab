"""
Sequence alignment — Needleman-Wunsch global alignment, from scratch.

Day 3 counted the amino acids in insulin. Counting cannot tell you
*where* two sequences differ, or whether a difference is one mutation
or a shift of everything after it. Alignment can. It is the workhorse
of bioinformatics: comparing a new sequence against known ones is how
we guess what it does (this is what BLAST does at scale, with local
alignment and statistics on top).

The algorithm (Needleman & Wunsch, 1970) fills a score table where
each cell is the best score for aligning the prefixes up to that
point, choosing among three moves:

    diagonal  -> align the two residues (match or mismatch)
    up        -> a gap in the second sequence (deletion)
    left      -> a gap in the first sequence (insertion)

Then it traces back from the bottom-right corner to recover the
alignment itself. Dynamic programming in one table: every subproblem
solved once, reused everywhere.

Scoring used here (a choice, stated openly so it can be disagreed
with): match +2, mismatch -1, gap -2. Real protein alignment uses
substitution matrices (BLOSUM62) that reward chemically similar
residues; the mechanics are identical.

Three comparisons:
    1. Human vs bovine insulin A chain (real sequences) — close
       relatives should align with no gaps and high identity.
    2. Human insulin A vs a simulated one-residue deletion — the
       trap: comparing position-by-position without gaps makes one
       deletion look like a dozen mismatches. One gap fixes it.
    3. A shuffled control — same amino acids, random order. If the
       score stays high, the method is only measuring composition.
       It should collapse (the control the learning notes insist on).

No external packages — plain Python.
"""

import random
import statistics

MATCH, MISMATCH, GAP = 2, -1, -2

# Insulin A chains, 21 amino acids each.
HUMAN_INSULIN_A = "GIVEQCCTSICSLYQLENYCN"    # UniProt P01308
BOVINE_INSULIN_A = "GIVEQCCASVCSLYQLENYCN"   # differs at positions 8 and 10


def needleman_wunsch(a: str, b: str,
                     match: int = MATCH, mismatch: int = MISMATCH,
                     gap: int = GAP) -> dict:
    """Global alignment of a and b. Returns score, aligned strings,
    identity counts. Traceback prefers diagonal, then up, then left
    when moves tie — a stated convention, since ties mean several
    alignments share the best score."""
    n, m = len(a), len(b)
    # score[i][j] = best score aligning a[:i] with b[:j]
    score = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        score[i][0] = score[i - 1][0] + gap
    for j in range(1, m + 1):
        score[0][j] = score[0][j - 1] + gap
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            diag = score[i - 1][j - 1] + (match if a[i - 1] == b[j - 1]
                                          else mismatch)
            score[i][j] = max(diag,
                              score[i - 1][j] + gap,   # gap in b
                              score[i][j - 1] + gap)   # gap in a

    # Traceback from the bottom-right corner.
    aligned_a, aligned_b = [], []
    i, j = n, m
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            step = match if a[i - 1] == b[j - 1] else mismatch
            if score[i][j] == score[i - 1][j - 1] + step:
                aligned_a.append(a[i - 1])
                aligned_b.append(b[j - 1])
                i, j = i - 1, j - 1
                continue
        if i > 0 and score[i][j] == score[i - 1][j] + gap:
            aligned_a.append(a[i - 1])
            aligned_b.append("-")
            i -= 1
        else:
            aligned_a.append("-")
            aligned_b.append(b[j - 1])
            j -= 1
    aligned_a = "".join(reversed(aligned_a))
    aligned_b = "".join(reversed(aligned_b))

    # Invariants: removing gaps must give back the originals, and the
    # columns must add up to the table's final score. If either ever
    # fails, the code is wrong, not the biology.
    assert aligned_a.replace("-", "") == a
    assert aligned_b.replace("-", "") == b
    column_score = sum(
        gap if "-" in (x, y) else match if x == y else mismatch
        for x, y in zip(aligned_a, aligned_b))
    assert column_score == score[n][m]

    identities = sum(1 for x, y in zip(aligned_a, aligned_b) if x == y)
    gaps = aligned_a.count("-") + aligned_b.count("-")
    return {
        "score": score[n][m],
        "aligned_a": aligned_a,
        "aligned_b": aligned_b,
        "length": len(aligned_a),
        "identities": identities,
        "identity_pct": round(100.0 * identities / len(aligned_a), 1),
        "gaps": gaps,
    }


def ungapped_identity(a: str, b: str) -> dict:
    """The naive comparison: line the sequences up at position 1 and
    count matches, no gaps allowed. Fine when nothing was inserted
    or deleted; misleading the moment something was."""
    pairs = list(zip(a, b))
    identities = sum(1 for x, y in pairs if x == y)
    return {"compared": len(pairs), "identities": identities,
            "identity_pct": round(100.0 * identities / len(pairs), 1)}


def show(title: str, a: str, b: str, result: dict) -> None:
    print(f"\n{title}")
    print(f"  {result['aligned_a']}")
    mid = "".join("|" if x == y else " " if "-" in (x, y) else "*"
                  for x, y in zip(result["aligned_a"], result["aligned_b"]))
    print(f"  {mid}")
    print(f"  {result['aligned_b']}")
    print(f"  score {result['score']}  |  identity "
          f"{result['identities']}/{result['length']} "
          f"({result['identity_pct']}%)  |  gaps {result['gaps']}")


if __name__ == "__main__":
    # Sanity: a sequence against itself is a perfect score.
    self_aln = needleman_wunsch(HUMAN_INSULIN_A, HUMAN_INSULIN_A)
    assert self_aln["score"] == MATCH * len(HUMAN_INSULIN_A)
    assert self_aln["identity_pct"] == 100.0
    print(f"Self-alignment check: score {self_aln['score']} "
          f"= {MATCH} x {len(HUMAN_INSULIN_A)} residues, 100% identity")

    # 1. Real relatives: human vs bovine insulin A chain.
    bovine = needleman_wunsch(HUMAN_INSULIN_A, BOVINE_INSULIN_A)
    show("1. Human vs bovine insulin A chain (real sequences)",
         HUMAN_INSULIN_A, BOVINE_INSULIN_A, bovine)
    diffs = [(k + 1, x, y) for k, (x, y) in
             enumerate(zip(HUMAN_INSULIN_A, BOVINE_INSULIN_A)) if x != y]
    print("  differences:", ", ".join(f"position {p}: {x}->{y}"
                                      for p, x, y in diffs))

    # 2. Simulated deletion: remove one residue (position 9, Ser).
    deleted = HUMAN_INSULIN_A[:8] + HUMAN_INSULIN_A[9:]
    naive = ungapped_identity(HUMAN_INSULIN_A, deleted)
    print(f"\n2. One-residue deletion (simulated mutant, Ser9 removed)")
    print(f"  naive position-by-position: {naive['identities']}/"
          f"{naive['compared']} identical ({naive['identity_pct']}%) "
          f"— looks heavily mutated")
    gapped = needleman_wunsch(HUMAN_INSULIN_A, deleted)
    show("  Needleman-Wunsch, one gap allowed to exist:",
         HUMAN_INSULIN_A, deleted, gapped)
    print("  one deletion, not a dozen mismatches — the gap is the truth")

    # 3. Shuffled control: same composition, destroyed order.
    rng = random.Random(42)
    shuffled = list(HUMAN_INSULIN_A)
    rng.shuffle(shuffled)
    shuffled = "".join(shuffled)
    control = needleman_wunsch(HUMAN_INSULIN_A, shuffled)
    show("3. Shuffled control (same amino acids, random order, seed 42)",
         HUMAN_INSULIN_A, shuffled, control)
    print("  composition alone earns almost nothing — order is the signal")
    # One shuffle is an anecdote; 200 shuffles are a null distribution.
    shuffle_scores = []
    for _ in range(200):
        trial = list(HUMAN_INSULIN_A)
        rng.shuffle(trial)
        shuffle_scores.append(
            needleman_wunsch(HUMAN_INSULIN_A, "".join(trial))["score"])
    mean, sd = statistics.mean(shuffle_scores), statistics.stdev(shuffle_scores)
    print(f"  200 shuffles: mean score {mean:.2f} (SD {sd:.2f}), "
          f"best {max(shuffle_scores)} — bovine's {bovine['score']} sits "
          f"{(bovine['score'] - mean) / sd:.1f} SD above the null")

    # 4. The scoring scheme is a modelling choice: a harsher gap
    # penalty still prefers one gap over a run of mismatches here,
    # but the score it reports changes. Compare scores only within
    # one scheme.
    print("\n4. Gap-penalty sensitivity (deletion example):")
    for gap_penalty in (-1, -2, -5, -10):
        r = needleman_wunsch(HUMAN_INSULIN_A, deleted, gap=gap_penalty)
        print(f"  gap {gap_penalty:>3}: score {r['score']:>3}, "
              f"gaps used {r['gaps']}, identity {r['identity_pct']}%")
