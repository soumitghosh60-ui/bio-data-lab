"""
DNA Toolkit — small utilities for basic sequence analysis.

Written as part of my learning journey into bioinformatics:
the meeting point of biology and data science.

Functions:
    gc_content(seq)        -> percentage of G and C bases
    transcribe(seq)        -> DNA coding strand to mRNA
    reverse_complement(seq)-> the reverse complement strand
    base_counts(seq)       -> count of each base as a dict
"""


def _clean(seq: str) -> str:
    """Normalise a sequence: uppercase, no whitespace."""
    return "".join(seq.upper().split())


def base_counts(seq: str) -> dict:
    seq = _clean(seq)
    return {base: seq.count(base) for base in "ACGT"}


def gc_content(seq: str) -> float:
    """GC content is a simple but real signal in genomics:
    it varies between species and along a genome."""
    seq = _clean(seq)
    if not seq:
        return 0.0
    gc = seq.count("G") + seq.count("C")
    return round(100.0 * gc / len(seq), 2)


def transcribe(seq: str) -> str:
    """Transcribe the coding (sense) DNA strand into mRNA: T -> U."""
    return _clean(seq).replace("T", "U")


def reverse_complement(seq: str) -> str:
    pairs = {"A": "T", "T": "A", "C": "G", "G": "C"}
    seq = _clean(seq)
    return "".join(pairs[base] for base in reversed(seq))


if __name__ == "__main__":
    # A short real fragment: the start of the human insulin gene (INS),
    # first 60 bases of the coding sequence.
    sample = "ATGGCCCTGTGGATGCGCCTCCTGCCCCTGCTGGCGCTGCTGGCCCTCTGGGGACCTGAC"

    print("Sequence:      ", sample)
    print("Length:        ", len(sample), "bases")
    print("Base counts:   ", base_counts(sample))
    print("GC content:    ", gc_content(sample), "%")
    print("mRNA:          ", transcribe(sample))
    print("Rev. complement:", reverse_complement(sample))
