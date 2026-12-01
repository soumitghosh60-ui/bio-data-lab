"""
Protein analysis — amino-acid composition of a real protein: human insulin.

Insulin is the classic first protein to analyse: it was the first protein
to have its amino-acid sequence worked out (Frederick Sanger, 1955, Nobel
Prize 1958), and it is small enough to hold in your head — 51 amino acids
in two chains (A: 21, B: 30) held together by disulfide bonds.

Sequences below are the mature human insulin chains (UniProt P01308).

What this script does:
    - amino_acid_composition(seq) -> counts and percentages for each residue
    - group_composition(seq)      -> hydrophobic / polar / acidic / basic split
    - molecular_weight(seq)       -> approximate mass in Daltons
    - cysteine / disulfide summary (insulin's 6 cysteines = 3 disulfide bonds)

No external packages needed — plain Python, so anyone can run it.
"""

# Average residue masses (Da) — the mass each amino acid contributes
# inside a chain (i.e. minus the water lost when the peptide bond forms).
RESIDUE_MASS = {
    "A": 71.08, "R": 156.19, "N": 114.10, "D": 115.09, "C": 103.14,
    "E": 129.12, "Q": 128.13, "G": 57.05, "H": 137.14, "I": 113.16,
    "L": 113.16, "K": 128.17, "M": 131.20, "F": 147.18, "P": 97.12,
    "S": 87.08, "T": 101.11, "W": 186.21, "Y": 163.18, "V": 99.14,
}

WATER_MASS = 18.02  # added back once per chain: the two terminal groups

# Chemical groups — the property that decides how a residue behaves
# in a folded protein.
GROUPS = {
    "Hydrophobic": set("AILMFWV"),
    "Polar (uncharged)": set("STNQCY"),
    "Acidic": set("DE"),
    "Basic": set("KRH"),
    "Special (flexible)": set("GP"),
}

# Full names, for readable output.
NAMES = {
    "A": "Alanine", "R": "Arginine", "N": "Asparagine", "D": "Aspartate",
    "C": "Cysteine", "E": "Glutamate", "Q": "Glutamine", "G": "Glycine",
    "H": "Histidine", "I": "Isoleucine", "L": "Leucine", "K": "Lysine",
    "M": "Methionine", "F": "Phenylalanine", "P": "Proline",
    "S": "Serine", "T": "Threonine", "W": "Tryptophan",
    "Y": "Tyrosine", "V": "Valine",
}

# Mature human insulin (UniProt P01308, chains A + B).
INSULIN_A = "GIVEQCCTSICSLYQLENYCN"          # 21 amino acids
INSULIN_B = "FVNQHLCGSHLVEALYLVCGERGFFYTPKT"  # 30 amino acids


def _clean(seq: str) -> str:
    """Normalise a sequence: uppercase, no whitespace."""
    return "".join(seq.upper().split())


def amino_acid_composition(seq: str) -> dict:
    """Counts and percentages of each amino acid present."""
    seq = _clean(seq)
    counts = {aa: seq.count(aa) for aa in NAMES if aa in seq}
    total = len(seq)
    return {
        aa: {"count": n, "percent": round(100.0 * n / total, 2)}
        for aa, n in sorted(counts.items(), key=lambda item: -item[1])
    }


def group_composition(seq: str) -> dict:
    """Share of each chemical group in the sequence."""
    seq = _clean(seq)
    total = len(seq)
    result = {}
    for group, members in GROUPS.items():
        n = sum(seq.count(aa) for aa in members)
        result[group] = {"count": n, "percent": round(100.0 * n / total, 2)}
    return result


def molecular_weight(seq: str) -> float:
    """Approximate molecular weight in Daltons.

    Sum of residue masses + one water molecule for the chain ends.
    (Real insulin is ~5808 Da; the small difference comes from using
    average residue masses — a rough estimate, not an exact one.)
    """
    seq = _clean(seq)
    return round(sum(RESIDUE_MASS[aa] for aa in seq) + WATER_MASS, 2)


def cysteine_summary(seq: str) -> dict:
    """Cysteines and the disulfide bonds they can form (2 Cys per bond)."""
    n_cys = _clean(seq).count("C")
    return {"cysteines": n_cys, "disulfide_bonds": n_cys // 2}


def report(name: str, seq: str) -> None:
    seq = _clean(seq)
    print(f"\n{name} — {len(seq)} amino acids")
    print("Sequence: ", seq)
    print("Mol. weight (approx):", molecular_weight(seq), "Da")
    print("Cysteines:", cysteine_summary(seq)["cysteines"],
          "->", cysteine_summary(seq)["disulfide_bonds"], "disulfide bonds")
    print("\nAmino-acid composition:")
    for aa, info in amino_acid_composition(seq).items():
        bar = "#" * info["count"]
        print(f"  {aa} {NAMES[aa]:<12} {info['count']:>2}  "
              f"{info['percent']:>5}%  {bar}")
    print("\nChemical groups:")
    for group, info in group_composition(seq).items():
        print(f"  {group:<20} {info['count']:>2}  {info['percent']:>5}%")


if __name__ == "__main__":
    report("Human insulin, chain A", INSULIN_A)
    report("Human insulin, chain B", INSULIN_B)
    report("Human insulin, A + B chains", INSULIN_A + INSULIN_B)
