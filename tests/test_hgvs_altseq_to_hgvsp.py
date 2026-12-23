"""Unit tests for AltSeqToHgvsp using synthetic proteins (no data provider needed)."""

from types import SimpleNamespace

import pytest

from hgvs.utils.altseq_to_hgvsp import AltSeqToHgvsp


def _build(ref_aa, alt_aa, *, variant_start_aa, is_frameshift, ref_tx="", alt_tx="", cds_start=1):
    common = {
        "cds_start": cds_start,
        "protein_accession": "NP_TEST.1",
        "is_substitution": False,
        "is_ambiguous": False,
        "frameshift_start": None,
    }
    ref = SimpleNamespace(
        aa_sequence=ref_aa,
        transcript_sequence=ref_tx,
        is_frameshift=False,
        variant_start_aa=None,
        **common,
    )
    alt = SimpleNamespace(
        aa_sequence=alt_aa,
        transcript_sequence=alt_tx,
        is_frameshift=is_frameshift,
        variant_start_aa=variant_start_aa,
        **common,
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
    ("alt_tx", "variant_start_aa", "expected"),
    [
        # a codon changes synonymously: name it, not where the edit is written
        ("ATGAAACTCTAAGCA", 2, "NP_TEST.1:p.(Leu3=)"),
        # only bases after the stop codon differ: the stop is retained
        ("ATGAAACTGTAAGGCA", 3, "NP_TEST.1:p.(Ter4Ter)"),
        # the transcript is unchanged (e.g. ``c.4=``): keep the variant position
        ("ATGAAACTGTAAGCA", 2, "NP_TEST.1:p.(Lys2=)"),
    ],
)
def test_unchanged_protein_names_changed_codon(alt_tx, variant_start_aa, expected):
    """A silent description is placed by comparing codons, so that it does not
    depend on how the variant is spelled (#977)."""
    actual = _build(
        "MKL*",
        "MKL*",
        variant_start_aa=variant_start_aa,
        is_frameshift=False,
        ref_tx="ATGAAACTGTAAGCA",
        alt_tx=alt_tx,
    )
    assert actual == expected


def test_silent_change_in_last_codon_without_stop_is_not_an_extension():
    """If the reference has no stop codon, its last residue is an ordinary residue."""
    actual = _build(
        "MKL",
        "MKL",
        variant_start_aa=2,
        is_frameshift=False,
        ref_tx="ATGAAACTG",
        alt_tx="ATGAAACTC",
    )
    assert actual == "NP_TEST.1:p.(Leu3=)"


def test_5utr_change_is_not_described_at_the_stop_codon():
    """A delins across the start of the CDS that only changes the 5'UTR
    (``c.-1_1delinsGA``) changes no codon, but the stop codon is not involved."""
    actual = _build(
        "MKL*",
        "MKL*",
        variant_start_aa=1,
        is_frameshift=False,
        ref_tx="CCATGAAACTGTAAGCA",
        alt_tx="CGATGAAACTGTAAGCA",
        cds_start=3,
    )
    assert actual == "NP_TEST.1:p.Met1?"
