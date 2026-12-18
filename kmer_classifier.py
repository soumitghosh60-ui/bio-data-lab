"""
Day 17 — k-mer classification: which species did this DNA come from?

Alignment (Days 13 and 16) compares two sequences directly. But if you
have a short DNA read and a reference panel, there is a cheaper idea:
chop sequences into overlapping words of length k (k-mers) and compare
word frequencies. Genomes have characteristic word usage, so a simple
multinomial Naive Bayes over k-mer counts can classify a read without
aligning anything. This is the idea behind tools like Kraken.

Sample (simulated) data, labelled as such: three fictional species,
each generating DNA from its own first-order Markov chain.

  - Species A and B have the SAME GC content (~50%) but different
    dinucleotide habits: A favours purine/pyrimidine alternation
    (R-Y-R-Y...), B favours runs (AAAA, TTTT, GGGG, CCCC).
  - Species C is GC-rich (~60%) with no strong dinucleotide habit.

That design is the experiment: a classifier that only looks at GC
content must fail on A vs B, while k-mers with k >= 2 should see the
difference. We test that honestly:

  1. Majority-class baseline (always guess the commonest species).
  2. GC-only classifier (nearest species mean GC from training data).
  3. Naive Bayes on k-mer counts for k = 1, 2, 3, 4, 6.
  4. Shorter reads: how accuracy decays as reads shrink.
  5. Shuffled-sequence control: shuffle the bases inside each test
     read (same GC, destroyed word order); accuracy must fall back
     to the GC-only level, or the k-mers are not doing the work.

Train/test split is strict: the classifier never sees test reads.
"""

import math
import random
from collections import Counter, defaultdict

BASES = "ACGT"
SPECIES = ["A (alternating)", "B (runs)", "C (GC-rich)"]
READ_LENGTH = 300
N_TRAIN = 150   # reads per species
N_TEST = 150    # reads per species
SEED = 17


# ----------------------------------------------------------------------
# Simulated species: first-order Markov chains over A, C, G, T.
# TRANSITIONS[species][current_base] = probabilities of the next base
# in A, C, G, T order.
# ----------------------------------------------------------------------
def _row(a, c, g, t):
    total = a + c + g + t
    return [a / total, c / total, g / total, t / total]


# A: after a purine (A/G) prefer a pyrimidine (C/T) and vice versa.
# Symmetric, so stationary GC stays ~50%.
_A = {
    "A": _row(2, 3, 2, 3),
    "C": _row(3, 2, 3, 2),
    "G": _row(2, 3, 2, 3),
    "T": _row(3, 2, 3, 2),
}
# B: prefer repeating the same base. Also symmetric, GC ~50%.
_B = {
    "A": _row(2, 1, 1, 1),
    "C": _row(1, 2, 1, 1),
    "G": _row(1, 1, 2, 1),
    "T": _row(1, 1, 1, 2),
}
# C: GC-rich, no dinucleotide habit (rows identical = independent bases).
_C = {b: _row(20, 30, 30, 20) for b in BASES}

TRANSITIONS = [_A, _B, _C]
START = [
    [0.25, 0.25, 0.25, 0.25],
    [0.25, 0.25, 0.25, 0.25],
    [0.20, 0.30, 0.30, 0.20],
]


def generate_read(species, length, rng):
    """One simulated DNA read from a species' Markov chain."""
    seq = [rng.choices(BASES, weights=START[species])[0]]
    for _ in range(length - 1):
        seq.append(rng.choices(BASES, weights=TRANSITIONS[species][seq[-1]])[0])
    return "".join(seq)


def make_dataset(n_per_species, length, rng):
    reads, labels = [], []
    for sp in range(len(SPECIES)):
        for _ in range(n_per_species):
            reads.append(generate_read(sp, length, rng))
            labels.append(sp)
    return reads, labels


def gc_content(seq):
    return (seq.count("G") + seq.count("C")) / len(seq)


# ----------------------------------------------------------------------
# Classifiers
# ----------------------------------------------------------------------
class GCClassifier:
    """Predict the species whose training mean GC is closest."""

    def fit(self, reads, labels):
        sums, counts = defaultdict(float), Counter()
        for read, lab in zip(reads, labels):
            sums[lab] += gc_content(read)
            counts[lab] += 1
        self.means = {lab: sums[lab] / counts[lab] for lab in counts}
        return self

    def predict(self, read):
        gc = gc_content(read)
        return min(self.means, key=lambda lab: abs(self.means[lab] - gc))


class KmerNaiveBayes:
    """Multinomial Naive Bayes over k-mer counts, Laplace smoothing."""

    def __init__(self, k, alpha=1.0):
        self.k = k
        self.alpha = alpha

    def _kmers(self, seq):
        return Counter(seq[i:i + self.k] for i in range(len(seq) - self.k + 1))

    def fit(self, reads, labels):
        self.classes = sorted(set(labels))
        counts = {c: Counter() for c in self.classes}
        totals = Counter()
        class_counts = Counter(labels)
        vocab = set()
        for read, lab in zip(reads, labels):
            km = self._kmers(read)
            counts[lab].update(km)
            totals[lab] += sum(km.values())
            vocab.update(km)
        self.vocab_size = len(vocab)
        # log P(kmer | class) with smoothing; unseen k-mers get the
        # smoothing floor, stored separately per class.
        self.log_prob = {}
        self.log_floor = {}
        for c in self.classes:
            denom = totals[c] + self.alpha * self.vocab_size
            self.log_prob[c] = {
                km: math.log((n + self.alpha) / denom)
                for km, n in counts[c].items()
            }
            self.log_floor[c] = math.log(self.alpha / denom)
        n = len(labels)
        self.log_prior = {c: math.log(class_counts[c] / n) for c in self.classes}
        return self

    def predict(self, read):
        km = self._kmers(read)
        best, best_score = None, -math.inf
        for c in self.classes:
            score = self.log_prior[c]
            lp, floor = self.log_prob[c], self.log_floor[c]
            for word, n in km.items():
                score += n * lp.get(word, floor)
            if score > best_score:
                best, best_score = c, score
        return best


def accuracy(predict_fn, reads, labels):
    correct = sum(1 for r, lab in zip(reads, labels) if predict_fn(r) == lab)
    return correct / len(labels)


def per_species_accuracy(predict_fn, reads, labels):
    out = []
    for sp in range(len(SPECIES)):
        pairs = [(r, lab) for r, lab in zip(reads, labels) if lab == sp]
        out.append(accuracy(predict_fn, [r for r, _ in pairs],
                            [lab for _, lab in pairs]))
    return out


def main():
    rng = random.Random(SEED)
    train_reads, train_labels = make_dataset(N_TRAIN, READ_LENGTH, rng)
    test_reads, test_labels = make_dataset(N_TEST, READ_LENGTH, rng)

    print("Sample (simulated) data: 3 fictional species, "
          f"{N_TRAIN} train + {N_TEST} test reads each, "
          f"{READ_LENGTH} bases per read.\n")

    print("Mean GC content in the test reads:")
    for sp, name in enumerate(SPECIES):
        gcs = [gc_content(r) for r, lab in zip(test_reads, test_labels)
               if lab == sp]
        print(f"  {name:18s} {sum(gcs) / len(gcs):.3f}")
    print("  -> A and B are indistinguishable by GC alone, by design.\n")

    # 1. Baselines -----------------------------------------------------
    majority = Counter(train_labels).most_common(1)[0][0]
    acc_majority = accuracy(lambda r: majority, test_reads, test_labels)
    print(f"Baseline 1, always guess '{SPECIES[majority]}': "
          f"{acc_majority:.1%} accuracy")

    gc_clf = GCClassifier().fit(train_reads, train_labels)
    acc_gc = accuracy(gc_clf.predict, test_reads, test_labels)
    per_gc = per_species_accuracy(gc_clf.predict, test_reads, test_labels)
    print(f"Baseline 2, GC content only:        {acc_gc:.1%} accuracy "
          f"(per species: " +
          ", ".join(f"{a:.0%}" for a in per_gc) + ")")
    print("  -> C is easy; A and B collapse into each other, as predicted.\n")

    # 2. k-mer Naive Bayes, varying k ---------------------------------
    print("Naive Bayes on k-mer counts:")
    results = {}
    for k in (1, 2, 3, 4, 6):
        clf = KmerNaiveBayes(k).fit(train_reads, train_labels)
        acc = accuracy(clf.predict, test_reads, test_labels)
        per = per_species_accuracy(clf.predict, test_reads, test_labels)
        results[k] = acc
        print(f"  k = {k}: {acc:.1%} accuracy  (per species: " +
              ", ".join(f"{a:.0%}" for a in per) +
              f"; vocabulary {clf.vocab_size} k-mers)")
    print("  -> k = 1 is just base composition (GC in disguise);")
    print("     k >= 2 sees dinucleotide habits and A/B separate.\n")

    # Sanity invariants: k=1 must behave like composition, k=2 must
    # clearly beat GC-only. If either fails, the code is wrong.
    assert results[2] > acc_gc + 0.10, "k=2 should beat GC-only clearly"
    assert results[1] < results[2], "k=1 should lose to k=2 here"

    # 3. Shorter reads --------------------------------------------------
    print("How short can a read be? (k = 3, fresh test reads each length)")
    clf3 = KmerNaiveBayes(3).fit(train_reads, train_labels)
    for length in (300, 150, 75, 40, 20):
        reads, labels = make_dataset(N_TEST, length, rng)
        acc = accuracy(clf3.predict, reads, labels)
        print(f"  {length:4d} bases: {acc:.1%} accuracy")
    print("  -> Fewer k-mers per read = noisier frequencies = more errors.\n")

    # 4. Shuffled-sequence control -------------------------------------
    # Shuffle the bases inside each test read: GC content is preserved
    # exactly, but every k-mer with k >= 2 is destroyed. If k-mers are
    # really doing the work, accuracy must fall back to roughly the
    # GC-only level. (A shuffled-LABEL control would be misleading
    # here: Naive Bayes amplifies tiny random differences between the
    # scrambled classes into a near-perfect clustering whose labels
    # are a random permutation, so its accuracy swings wildly instead
    # of sitting at chance.)
    shuffled_reads = []
    for read in test_reads:
        bases = list(read)
        rng.shuffle(bases)
        shuffled_reads.append("".join(bases))
    assert all(gc_content(a) == gc_content(b)
               for a, b in zip(test_reads, shuffled_reads))
    acc_control = accuracy(clf3.predict, shuffled_reads, test_labels)
    print(f"Shuffled-sequence control (k = 3): {acc_control:.1%} accuracy")
    print(f"  -> Same GC as before, destroyed word order: back near the "
          f"GC-only {acc_gc:.1%}.")
    print("     The gap between this and 99%+ is the k-mer signal itself.")
    assert acc_control < acc_gc + 0.10, "shuffling must destroy the signal"


if __name__ == "__main__":
    main()
