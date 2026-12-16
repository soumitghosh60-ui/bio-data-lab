"""Day 15 - Motif finding: discovering a hidden pattern in DNA.

A transcription factor binds a short DNA pattern (a motif) near the
genes it regulates. The pattern is never perfectly conserved: each
binding site is a slightly mutated copy. So the real question is not
"find this exact string" but "which pattern is hiding in these
sequences, and how do I know it is not chance?"

This script works on SAMPLE (simulated) data, labelled as such:
50 promoter-like sequences of 100 bases, each with one planted
8-base motif instance drawn from a known position weight matrix
(PWM) - the consensus is TATAAATA, a TATA-box-like pattern, but
individual sites vary. The discovery is blind: the planted
positions are never used until the final check.

Three steps, the way real motif finders (MEME and friends) think:

1. Count every 6-mer and compare against what base composition
   alone predicts. The signal is the EXCESS count (observed minus
   expected): a z-score alone promotes rare GC-rich k-mers whose
   expected count is a fraction of one, where a handful of chance
   hits looks like many standard deviations.
2. Collect the windows around the best 6-mer (trying each offset
   of the 6-mer inside an 8-wide window, keeping the alignment
   whose PWM carries the most information), then refine: rescan
   every sequence with the PWM, rebuild it from the best windows,
   repeat until stable. That scan-rebuild loop is the heart of
   MEME-style motif finding. The PWM's information content (bits)
   says how much each position actually matters.
3. Scan every sequence with the PWM (log-odds score) and check
   recovery: does the best-scoring window overlap the planted
   site? A shuffled-sequence control gives the null distribution -
   the same discipline as Day 13's shuffled insulin.

Run: python motif_finding.py
"""

import math
import random
from collections import Counter

BASES = "ACGT"
SEED = 15
N_SEQ = 50
SEQ_LEN = 100
MOTIF_LEN = 8
# True PWM used to plant sites (rows = positions, P(A),P(C),P(G),P(T)).
# Consensus TATAAATA; some positions are strict, some are sloppy -
# that variation is exactly what a PWM exists to capture.
TRUE_PWM = [
    (0.05, 0.05, 0.05, 0.85),  # T
    (0.85, 0.05, 0.05, 0.05),  # A
    (0.05, 0.05, 0.05, 0.85),  # T
    (0.80, 0.05, 0.10, 0.05),  # A
    (0.75, 0.10, 0.05, 0.10),  # A
    (0.70, 0.05, 0.20, 0.05),  # A (G tolerated)
    (0.05, 0.10, 0.05, 0.80),  # T
    (0.65, 0.15, 0.10, 0.10),  # A (sloppiest position)
]
BACKGROUND = (0.30, 0.20, 0.20, 0.30)  # A, C, G, T - AT-rich promoters


def draw(rng, probs):
    r = rng.random()
    total = 0.0
    for base, p in zip(BASES, probs):
        total += p
        if r < total:
            return base
    return BASES[-1]


def make_sequences(rng):
    """Simulated promoters, each with one planted motif instance."""
    sequences, planted = [], []
    for _ in range(N_SEQ):
        seq = [draw(rng, BACKGROUND) for _ in range(SEQ_LEN)]
        start = rng.randrange(SEQ_LEN - MOTIF_LEN)
        site = "".join(draw(rng, row) for row in TRUE_PWM)
        seq[start:start + MOTIF_LEN] = site
        sequences.append("".join(seq))
        planted.append((start, site))
    return sequences, planted


def kmer_enrichment(sequences, k=6):
    """Observed 6-mer counts vs expectation from base composition."""
    counts = Counter()
    base_counts = Counter()
    for seq in sequences:
        base_counts.update(seq)
        for i in range(len(seq) - k + 1):
            counts[seq[i:i + k]] += 1
    total_bases = sum(base_counts.values())
    freq = {b: base_counts[b] / total_bases for b in BASES}
    n_windows = sum(len(s) - k + 1 for s in sequences)
    rows = []
    for kmer, observed in counts.items():
        p = math.prod(freq[b] for b in kmer)
        expected = n_windows * p
        # Poisson-flavoured z: how many SDs above chance?
        z = (observed - expected) / math.sqrt(expected)
        rows.append((kmer, observed, expected, z))
    return sorted(rows, key=lambda r: -r[3]), freq


def collect_windows(sequences, seed_kmer, offset, width=MOTIF_LEN,
                    max_mismatch=1):
    """Best window per sequence with the seed at a fixed offset.

    The seed is a 6-mer from inside an 8-base motif, but which
    offset it sits at is unknown - the caller tries each one.
    Fixing the offset matters: letting each sequence choose its
    own offset mixes three reading frames and smears the PWM.
    """
    k = len(seed_kmer)
    windows = []
    for seq in sequences:
        best = None  # (mismatches, start)
        for start in range(len(seq) - width + 1):
            window = seq[start:start + width]
            mism = sum(a != b for a, b in
                       zip(window[offset:offset + k], seed_kmer))
            if best is None or mism < best[0]:
                best = (mism, start)
        if best is not None and best[0] <= max_mismatch:
            windows.append(seq[best[1]:best[1] + width])
    return windows


def refine(sequences, windows, background, max_rounds=10):
    """Scan-rebuild loop: PWM -> best window per sequence -> new PWM.

    Returns (pwm, info, rounds) once the window set stops changing.
    """
    for round_no in range(1, max_rounds + 1):
        pwm, info = build_pwm(windows, background)
        new_windows = []
        for seq in sequences:
            _score, start = scan(seq, pwm, background)
            new_windows.append(seq[start:start + MOTIF_LEN])
        if new_windows == windows:
            return pwm, info, round_no
        windows = new_windows
    pwm, info = build_pwm(windows, background)
    return pwm, info, max_rounds


def build_pwm(windows, background, pseudocount=0.5):
    """PWM with pseudocounts, plus per-position information content."""
    width = len(windows[0])
    pwm, info = [], []
    for pos in range(width):
        col = Counter(w[pos] for w in windows)
        probs = tuple(
            (col.get(b, 0) + pseudocount * background[i])
            / (len(windows) + pseudocount)
            for i, b in enumerate(BASES)
        )
        pwm.append(probs)
        # Information content in bits vs background (max 2 bits).
        bits = sum(p * math.log2(p / background[i])
                   for i, p in enumerate(probs))
        info.append(bits)
    return pwm, info


def scan(seq, pwm, background):
    """Best log-odds window in one sequence: (score, start)."""
    width = len(pwm)
    log_odds = [{b: math.log2(pwm[pos][i] / background[i])
                 for i, b in enumerate(BASES)} for pos in range(width)]
    best = (-math.inf, -1)
    for start in range(len(seq) - width + 1):
        score = sum(log_odds[pos][seq[start + pos]] for pos in range(width))
        if score > best[0]:
            best = (score, start)
    return best


def main():
    rng = random.Random(SEED)
    sequences, planted = make_sequences(rng)
    print(f"Sample data: {N_SEQ} simulated promoters x {SEQ_LEN} bases, "
          f"one planted {MOTIF_LEN}-base site each (consensus TATAAATA).")
    print("Discovery below never uses the planted positions.\n")

    # --- Step 1: which 6-mer is enriched beyond base composition? ---
    ranked, freq = kmer_enrichment(sequences, k=6)
    by_excess = sorted(ranked, key=lambda r: -(r[1] - r[2]))
    print("Base composition:", {b: round(freq[b], 3) for b in BASES})
    print("Top 6-mers by excess count (observed - expected):")
    print(f"  {'k-mer':<8} {'observed':>8} {'expected':>8} {'excess':>7}")
    for kmer, obs, exp, _z in by_excess[:5]:
        print(f"  {kmer:<8} {obs:>8} {exp:>8.1f} {obs - exp:>7.1f}")
    seed_kmer = by_excess[0][0]
    print(f"\nSeed k-mer: {seed_kmer} "
          f"(a piece of the planted consensus, found blind)")

    # --- Step 2: windows around the seed -> PWM, refined ---
    background = tuple(freq[b] for b in BASES)
    best = None  # (total info, offset, pwm, info, rounds, n_windows)
    for offset in range(MOTIF_LEN - len(seed_kmer) + 1):
        windows = collect_windows(sequences, seed_kmer, offset)
        pwm, info, rounds = refine(sequences, windows, background)
        print(f"  offset {offset}: {len(windows)} seed windows, "
              f"refined PWM carries {sum(info):.2f} bits")
        if best is None or sum(info) > best[0]:
            best = (sum(info), offset, pwm, info, rounds, len(windows))
    _total, offset, pwm, info, rounds, n_windows = best
    consensus = "".join(BASES[max(range(4), key=lambda i: row[i])]
                        for row in pwm)
    print(f"\nBest alignment: seed at offset {offset}, "
          f"scan-rebuild loop stable after {rounds} rounds")
    print(f"Recovered consensus: {consensus}  (planted: TATAAATA)")
    print("Information content per position (bits, max 2):")
    print("  " + "  ".join(f"{c}:{bits:.2f}"
                            for c, bits in zip(consensus, info)))
    print(f"  total {sum(info):.2f} bits - the strict positions carry "
          f"the signal, the sloppy ones barely vote")

    # --- Step 3: scan back, check recovery, shuffled control ---
    recovered = 0
    exact = 0
    scores = []
    for seq, (true_start, _site) in zip(sequences, planted):
        score, start = scan(seq, pwm, background)
        scores.append(score)
        # Recovered if the best window overlaps the planted site.
        if abs(start - true_start) < MOTIF_LEN:
            recovered += 1
        if start == true_start:
            exact += 1
    shuffled_scores = []
    for seq in sequences:
        letters = list(seq)
        rng.shuffle(letters)
        shuffled_scores.append(scan("".join(letters), pwm, background)[0])
    mean = lambda xs: sum(xs) / len(xs)
    sd = lambda xs: math.sqrt(mean([(x - mean(xs)) ** 2 for x in xs]))
    print(f"\nScan recovery: best window overlaps the planted site in "
          f"{recovered}/{N_SEQ} promoters ({exact} at the exact position)")
    print(f"Best-window score: real mean {mean(scores):.2f} bits "
          f"(SD {sd(scores):.2f}) vs shuffled mean "
          f"{mean(shuffled_scores):.2f} bits (SD {sd(shuffled_scores):.2f})")
    print("Shuffling keeps composition and destroys order - the score "
          "gap is the motif, not the AT-richness.")

    # Invariants: a PWM row is a probability distribution, and the
    # consensus site must outscore a shuffled one on average.
    assert all(abs(sum(row) - 1.0) < 1e-9 for row in pwm)
    assert mean(scores) > mean(shuffled_scores) + 3
    assert recovered >= N_SEQ * 0.5
    print("\nAll checks passed.")


if __name__ == "__main__":
    main()
