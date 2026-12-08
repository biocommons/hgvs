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
        # stop rebuilt at the reference position: described by the changed residues
        ("MKLVA*", "MKLGA*", 4, "NP_TEST.1:p.(Val4Gly)"),
        ("MKLVA*", "MKGRA*", 3, "NP_TEST.1:p.(Leu3_Val4delinsGlyArg)"),
        # protein unchanged: silent, with or without a stop in the reference
        ("MKLVA*", "MKLVA*", 3, "NP_TEST.1:p.(Leu3=)"),
        ("MKLVA", "MKLVA", 3, "NP_TEST.1:p.(Leu3=)"),
    ],
)
def test_frameshifting_edit_is_fs_only_when_c_terminus_changes(
    ref_aa, alt_aa, variant_start_aa, expected
):
    """An edit flagged as frame-shifting at the nucleotide level is described as ``fs``
    only when the protein changes and its stop is not at the reference position (#960)."""
    assert _build(ref_aa, alt_aa, variant_start_aa=variant_start_aa, is_frameshift=True) == expected
