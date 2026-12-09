"""Temporary module for the Copilot review smoke test (#990). Do not merge."""


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence (ACGTN, either case)."""
    comp = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
    return "".join(comp[b.upper()] for b in seq)
