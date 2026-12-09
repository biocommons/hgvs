"""Temporary module for the Claude review smoke test (#986). Do not merge."""


def overlap_length(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    """Return the number of positions shared by two 1-based, fully closed intervals."""
    return max(0, min(a_end, b_end) - max(a_start, b_start))
