"""Unit tests for AltSeqToHgvsp using synthetic proteins (no data provider needed)."""

from types import SimpleNamespace

import pytest

from hgvs.utils.altseq_to_hgvsp import AltSeqToHgvsp


def _build(ref_aa, alt_aa, *, variant_start_aa, is_frameshift):
    common = {
        "protein_accession": "NP_TEST.1",
        "is_substitution": False,
        "is_ambiguous": False,
        "frameshift_start": None,
    }
    ref = SimpleNamespace(aa_sequence=ref_aa, is_frameshift=False, variant_start_aa=None, **common)
    alt = SimpleNamespace(
        aa_sequence=alt_aa, is_frameshift=is_frameshift, variant_start_aa=variant_start_aa, **common
    )
    return str(AltSeqToHgvsp(ref, alt).build_hgvsp())


@pytest.mark.parametrize(
    ("ref_aa", "alt_aa", "variant_start_aa", "expected"),
    [
        # stop moves: a frameshift
        ("MKLVA*", "MKLGRT*", 4, "NP_TEST.1:p.(Val4GlyfsTer4)"),
        # no stop in the alt protein: the new C-terminus is unknown, still a frameshift
        ("MKLVA*", "MKLGRTP", 4, "NP_TEST.1:p.(Val4GlyfsTer?)"),
        # stop at the reference position: still a frameshift, as the protein changes
        ("MKLVA*", "MKLGA*", 4, "NP_TEST.1:p.(Val4GlyfsTer3)"),
        ("MKLVA*", "MKGRA*", 3, "NP_TEST.1:p.(Leu3GlyfsTer4)"),
        # the description does not depend on where the new stop lands (#1002):
        # one residue before, exactly at, and one residue after the reference stop
        ("MKLVASTPEQ*", "MKGRWCHNI*", 3, "NP_TEST.1:p.(Leu3GlyfsTer8)"),
        ("MKLVASTPEQ*", "MKGRWCHNID*", 3, "NP_TEST.1:p.(Leu3GlyfsTer9)"),
        ("MKLVASTPEQ*", "MKGRWCHNIDF*", 3, "NP_TEST.1:p.(Leu3GlyfsTer10)"),
        # protein unchanged: silent, with or without a stop in the reference
        ("MKLVA*", "MKLVA*", 3, "NP_TEST.1:p.(Leu3=)"),
        ("MKLVA", "MKLVA", 3, "NP_TEST.1:p.(Leu3=)"),
    ],
)
def test_frameshifting_edit_is_fs_only_when_protein_changes(
    ref_aa, alt_aa, variant_start_aa, expected
):
    """An edit flagged as frame-shifting at the nucleotide level is described as ``fs``
    whenever the protein changes (#1002), and as silent when it does not (#960)."""
    assert _build(ref_aa, alt_aa, variant_start_aa=variant_start_aa, is_frameshift=True) == expected


@pytest.mark.parametrize(
    ("ref_aa", "alt_aa", "variant_start_aa"),
    [
        # only the stop codon is deleted
        ("MKLVA*", "MKLVA", 6),
        # the last residue is deleted along with the stop codon
        ("MKLVA*", "MKLV", 5),
        # the scan starts on unchanged residues and reaches the end of the alt protein
        ("MKLVA*", "MKLV", 3),
    ],
)
def test_frameshifting_edit_leaving_stopless_prefix_is_unknown(ref_aa, alt_aa, variant_start_aa):
    """A deletion running to the end of the transcript can leave a reference prefix
    with no stop codon: the new C-terminus cannot be predicted (#1005)."""
    result = _build(ref_aa, alt_aa, variant_start_aa=variant_start_aa, is_frameshift=True)
    assert result == "NP_TEST.1:p.?"
