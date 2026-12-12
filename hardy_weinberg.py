"""
Day 11 — Hardy-Weinberg equilibrium and what breaks it.

Population genetics in one script, three experiments:

1. Equilibrium: start with genotype frequencies that are NOT in
   Hardy-Weinberg proportions, let the population mate at random,
   and watch the genotype frequencies snap to p^2, 2pq, q^2 in a
   single generation — while the allele frequency p never moves.
2. Genetic drift: Wright-Fisher simulation of small vs large
   populations. In a small population, random sampling of alleles
   each generation makes p wander until an allele is fixed or lost.
3. Selection: a recessive allele that harms only aa individuals
   declines very slowly, because most copies hide in heterozygotes
   where selection cannot see them.

All populations here are simulated (sample data, labelled as such).
Running the script also saves a chart: hardy_weinberg.png
"""

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

RNG = np.random.default_rng(11)


def hw_genotypes(p: float) -> tuple[float, float, float]:
    """Hardy-Weinberg genotype frequencies (AA, Aa, aa) for allele freq p."""
    q = 1.0 - p
    return p * p, 2 * p * q, q * q


def allele_freq(freq_AA: float, freq_Aa: float) -> float:
    """Allele frequency of A from genotype frequencies."""
    return freq_AA + 0.5 * freq_Aa


def experiment_equilibrium() -> None:
    print("=" * 64)
    print("1) EQUILIBRIUM: one generation of random mating is enough")
    print("=" * 64)
    # Start far from equilibrium: too many homozygotes, almost no Aa.
    freqs = (0.60, 0.10, 0.30)  # AA, Aa, aa
    p = allele_freq(freqs[0], freqs[1])
    print(f"Generation 0 genotypes  AA={freqs[0]:.3f}  Aa={freqs[1]:.3f}  "
          f"aa={freqs[2]:.3f}   ->  p = {p:.3f}")
    for gen in range(1, 4):
        freqs = hw_genotypes(p)  # random mating: gametes combine at random
        p_new = allele_freq(freqs[0], freqs[1])
        print(f"Generation {gen} genotypes  AA={freqs[0]:.3f}  Aa={freqs[1]:.3f}  "
              f"aa={freqs[2]:.3f}   ->  p = {p_new:.3f}")
        assert abs(p_new - p) < 1e-12, "allele frequency must not move"
    print("Genotype frequencies jump to p^2, 2pq, q^2 in ONE generation")
    print("and then stay there. The allele frequency never changes:")
    print("mating shuffles alleles into genotypes, it does not create")
    print("or destroy them. Evolution needs a force that moves p.\n")


def drift_paths(pop_size: int, generations: int, replicates: int,
                p0: float = 0.5) -> np.ndarray:
    """Wright-Fisher drift: each generation, 2N alleles are sampled
    binomially from the current allele frequency."""
    paths = np.empty((replicates, generations + 1))
    paths[:, 0] = p0
    p = np.full(replicates, p0)
    for gen in range(1, generations + 1):
        counts = RNG.binomial(2 * pop_size, p)
        p = counts / (2 * pop_size)
        paths[:, gen] = p
    return paths


def experiment_drift() -> tuple[np.ndarray, np.ndarray]:
    print("=" * 64)
    print("2) GENETIC DRIFT: small populations wander, large ones don't")
    print("=" * 64)
    generations, replicates = 50, 200
    small = drift_paths(pop_size=20, generations=generations,
                        replicates=replicates)
    large = drift_paths(pop_size=1000, generations=generations,
                        replicates=replicates)
    for label, paths, n in [("N = 20  ", small, 20),
                            ("N = 1000", large, 1000)]:
        final = paths[:, -1]
        fixed_or_lost = np.mean((final == 0.0) | (final == 1.0)) * 100
        print(f"{label}: after {generations} generations, p has mean "
              f"{final.mean():.3f}, SD {final.std():.3f}; "
              f"{fixed_or_lost:.0f}% of populations have fixed or lost "
              f"the allele entirely.")
    print("Drift has no direction — the mean stays at 0.5 — but the")
    print("spread (variance) grows, and it grows 50x faster at N=20")
    print("than at N=1000 — drift variance per generation is p(1-p)/2N.")
    print("In a tiny population, chance alone can erase an allele that")
    print("selection never touched.\n")
    return small, large


def experiment_selection() -> np.ndarray:
    print("=" * 64)
    print("3) SELECTION: a harmful recessive allele hides")
    print("=" * 64)
    s = 0.2          # aa individuals have fitness 1 - s = 0.8
    q = 0.5          # starting frequency of the recessive allele a
    generations = 50
    qs = [q]
    for _ in range(generations):
        p = 1.0 - q
        # Mean fitness, then q after selection (standard recursion).
        w_bar = 1.0 - s * q * q
        q = q * (1.0 - s * q) / w_bar
        qs.append(q)
    qs = np.array(qs)
    print(f"Fitnesses: AA = 1.0, Aa = 1.0, aa = {1 - s:.1f}  (s = {s})")
    print(f"q starts at {qs[0]:.3f}, after 10 generations {qs[10]:.3f}, "
          f"after {generations} generations {qs[-1]:.3f}.")
    # Where do the a alleles actually sit?
    for q_val in (0.5, 0.1, 0.01):
        p_val = 1.0 - q_val
        frac_in_heterozygotes = (2 * p_val * q_val) / (2 * q_val)
        print(f"  q = {q_val:<5}: {frac_in_heterozygotes * 100:5.1f}% of all "
              f"a alleles are carried by heterozygotes (Aa), "
              f"invisible to selection.")
    print("That is why recessive disease alleles persist: at q = 0.01")
    print("only 1 in 10,000 people is aa, but ~1 in 50 is a carrier,")
    print("and 99% of the allele copies sit in those carriers.\n")
    return qs


def make_chart(small: np.ndarray, large: np.ndarray, qs: np.ndarray) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    gens = np.arange(small.shape[1])
    for paths, ax, title in [
        (small, axes[0], "Drift, N = 20 (200 populations)"),
        (large, axes[1], "Drift, N = 1000 (200 populations)"),
    ]:
        for row in paths[:60]:  # plot a readable subset
            ax.plot(gens, row, lw=0.6, alpha=0.5)
        ax.set_ylim(-0.03, 1.03)
        ax.set_xlabel("Generation")
        ax.set_ylabel("Allele frequency p")
        ax.set_title(title, fontsize=10)
    axes[2].plot(np.arange(len(qs)), qs, color="crimson", lw=2)
    axes[2].set_xlabel("Generation")
    axes[2].set_ylabel("Recessive allele frequency q")
    axes[2].set_title("Selection against aa (s = 0.2)", fontsize=10)
    fig.tight_layout()
    fig.savefig("hardy_weinberg.png", dpi=150)
    print("Chart saved: hardy_weinberg.png")


if __name__ == "__main__":
    experiment_equilibrium()
    small, large = experiment_drift()
    qs = experiment_selection()
    make_chart(small, large, qs)
