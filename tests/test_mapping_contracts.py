"""Check the public parser and mapper interfaces used by typed callers."""

from typing import assert_type

import pytest

from hgvs.alignmentmapper import AlignmentMapper
from hgvs.assemblymapper import AssemblyMapper
from hgvs.dataproviders.interface import Interface
from hgvs.exceptions import HGVSInvalidIntervalError
from hgvs.location import BaseOffsetInterval, Interval
from hgvs.parsers import OMETA_GRAMMAR, PYPARSING_GRAMMAR, Parser
from hgvs.sequencevariant import SequenceVariant
from hgvs.variantmapper import VariantMapper


@pytest.mark.parametrize("grammar", [OMETA_GRAMMAR, PYPARSING_GRAMMAR])
def test_public_parser_rules(grammar: str) -> None:
    """Both backends install the documented interval and protein parsers."""
    parser = Parser(grammar_fn=grammar)

    interval = assert_type(parser.parse_c_interval("22+1"), BaseOffsetInterval)
    protein = assert_type(parser.parse_p_variant("NP_012345.6:p.Ala22Trp"), SequenceVariant)

    assert str(interval) == "22+1"
    assert str(protein) == "NP_012345.6:p.Ala22Trp"
    assert parser.parse_p_posedit_special("?") is None


@pytest.mark.parametrize("nested_start", [True, False], ids=["nested-start", "nested-end"])
def test_mixed_transcript_endpoints(hdp: Interface, parser: Parser, nested_start: bool) -> None:
    """A single nested endpoint cannot be flattened without losing a bound."""
    mapper = AlignmentMapper(hdp, "NM_001637.3", "NC_000007.13", "splign")
    # Parsing a whole uncertain interval wraps both endpoints, even the single position.
    start = parser.parse_n_interval("10_20") if nested_start else parser.parse_n_pos("10")
    end = parser.parse_n_pos("30") if nested_start else parser.parse_n_interval("20_30")
    positions = Interval(start=start, end=end)

    with pytest.raises(HGVSInvalidIntervalError, match="only one nested endpoint"):
        mapper.n_to_g(positions)


def test_explicit_alignment(hdp: Interface, parser: Parser) -> None:
    """A base-class caller can override the assembly and alignment method together."""
    mapper: VariantMapper = AssemblyMapper(hdp, assembly_name="GRCh38", alt_aln_method="blat")
    coding = parser.parse("NM_001637.3:c.1582G>A")
    transcript = parser.parse("NM_001637.3:n.1983G>A")
    accession = "NC_000007.13"

    from_c = mapper.c_to_g(coding, accession, "splign")
    from_n = mapper.n_to_g(transcript, accession, alt_aln_method="splign")
    from_t = mapper.t_to_g(transcript, alt_ac=accession, alt_aln_method="splign")

    assert str(from_c) == str(from_n) == str(from_t) == "NC_000007.13:g.36561662C>T"
