#!/usr/bin/env python3
"""
punnett.py — Mendelian genetics: Punnett squares + offspring ratio simulator

Day 6 of Bio Data Lab.

A Punnett square is the classic way to predict the offspring of a cross.
Each parent contributes one allele for each gene, at random. With one gene
(monohybrid) there are 4 equally likely combinations; with two genes
(dihybrid) there are 16.

This script:
  1. draws a Punnett square for a monohybrid cross (pea plant height:
     T = tall, dominant; t = dwarf, recessive),
  2. draws one for a dihybrid cross (seed shape + seed colour in peas:
     R = round, r = wrinkled; Y = yellow, y = green) — the famous 9:3:3:1,
  3. simulates thousands of random offspring and checks the simulated
     ratios against Mendel's expected ratios (with a chi-square check).

Pure standard library — no dependencies.

Run:  python punnett.py
"""

import random
from collections import Counter


def gametes(genotype):
    """All possible gametes from a diploid genotype, e.g. 'Tt' -> ['T', 't']."""
    # One allele per gene; genes are the positions of the string.
    if len(genotype) == 2:  # one gene, two alleles
        return [genotype[0], genotype[1]]
    # Two genes: split 'RrYy' into gene pairs ('Rr', 'Yy'), then combine.
    pairs = [genotype[i:i + 2] for i in range(0, len(genotype), 2)]
    combos = [""]
    for pair in pairs:
        combos = [c + a for c in combos for a in pair]
    return combos


def punnett_square(parent1, parent2):
    """Return a dict: offspring genotype -> count of the 16 (or 4) boxes."""
    g1, g2 = gametes(parent1), gametes(parent2)
    counts = Counter()
    for a in g1:
        for b in g2:
            # Order alleles within each gene pair so 'tT' becomes 'Tt'.
            genotype = "".join(
                "".join(sorted(a[i] + b[i])) for i in range(len(a))
            )
            counts[genotype] += 1
    return counts


def phenotype(genotype, dominant_by_gene):
    """Map a genotype to its phenotype given the dominant allele per gene."""
    traits = []
    for i, dom in enumerate(dominant_by_gene):
        pair = genotype[2 * i:2 * i + 2]
        traits.append("dominant" if dom in pair else "recessive")
    return " / ".join(traits)


def show_square(title, parent1, parent2, pheno_labels):
    """Print a Punnett square with genotype counts and phenotype ratios."""
    counts = punnett_square(parent1, parent2)
    total = sum(counts.values())
    print(f"\n{title}")
    print(f"Cross: {parent1} x {parent2}   (each box = 1/{total} of offspring)")
    print("-" * len(title))

    pheno_counts = Counter()
    for genotype, n in sorted(counts.items()):
        pheno = phenotype(genotype, pheno_labels)
        pheno_counts[pheno] += n
        print(f"  {genotype:>6} : {n} box(es)  -> {pheno}")

    print("Phenotype ratio:")
    for pheno, n in pheno_counts.most_common():
        print(f"  {pheno:<22} {n}/{total}  ({100 * n / total:.1f}%)")
    return pheno_counts


def simulate_offspring(parent1, parent2, pheno_labels, n=10000, seed=42):
    """Simulate n random offspring; return observed phenotype counts."""
    rng = random.Random(seed)
    g1, g2 = gametes(parent1), gametes(parent2)
    observed = Counter()
    for _ in range(n):
        a, b = rng.choice(g1), rng.choice(g2)
        genotype = "".join("".join(sorted(a[i] + b[i])) for i in range(len(a)))
        observed[phenotype(genotype, pheno_labels)] += 1
    return observed


def chi_square(observed, expected, n):
    """Chi-square statistic and a rough verdict (df = classes - 1)."""
    chi2 = sum((observed.get(k, 0) - n * p) ** 2 / (n * p)
               for k, p in expected.items())
    return chi2


def main():
    # --- 1. Monohybrid: Tt x Tt (pea plant height) ---
    mono = show_square(
        "Monohybrid cross — pea plant height (T = tall, t = dwarf)",
        "Tt", "Tt", ["T"],
    )

    # --- 2. Dihybrid: RrYy x RrYy (seed shape + colour) ---
    di = show_square(
        "Dihybrid cross — pea seeds (R = round, r = wrinkled; "
        "Y = yellow, y = green)",
        "RrYy", "RrYy", ["R", "Y"],
    )

    # --- 3. Simulation: does random mating match Mendel? ---
    n = 10000
    expected_di = {
        "dominant / dominant": 9 / 16,
        "dominant / recessive": 3 / 16,
        "recessive / dominant": 3 / 16,
        "recessive / recessive": 1 / 16,
    }
    observed = simulate_offspring("RrYy", "RrYy", ["R", "Y"], n=n)
    chi2 = chi_square(observed, expected_di, n)

    print(f"\nSimulation — {n:,} random offspring of RrYy x RrYy")
    print("Phenotype           expected    observed")
    for pheno, p in expected_di.items():
        print(f"  {pheno:<22} {100 * p:>6.1f}%  {100 * observed[pheno] / n:>7.2f}%"
              f"  ({observed[pheno]:,} offspring)")
    print(f"\nChi-square = {chi2:.2f} on 3 degrees of freedom.")
    print("Critical value at 5% significance is 7.81, so chi-square < 7.81")
    print("means the simulated ratios agree with Mendel's 9:3:3:1 — as they")
    print("should, because random allele choice IS the mechanism behind the")
    print("ratio. Mendel's ratios are probability, not destiny: with only")
    print("4 offspring, 9:3:3:1 is a hope; with 10,000 it is a near-certainty.")

    # --- 4. The same point, small sample ---
    small = simulate_offspring("RrYy", "RrYy", ["R", "Y"], n=16, seed=7)
    print("\nSame cross, only 16 offspring (seed 7) — small samples are noisy:")
    for pheno in expected_di:
        print(f"  {pheno:<22} expected {100 * expected_di[pheno]:.1f}%  "
              f"observed {100 * small[pheno] / 16:.1f}%")


if __name__ == "__main__":
    main()
