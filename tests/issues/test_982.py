"""https://github.com/biocommons/hgvs/issues/982

The parsers must accept a trailing ``*`` in a multi-residue 3-letter protein
alt (``delinsLeu*``), as ``p_term_asterisk`` formats it, and read it the same
as ``Ter``.
"""

import pytest

from hgvs.exceptions import HGVSParseError
from hgvs.parsers import OMETA_GRAMMAR, PYPARSING_GRAMMAR, Parser

CONF = {"p_term_asterisk": True}


@pytest.fixture(scope="module", params=[OMETA_GRAMMAR, PYPARSING_GRAMMAR])
def parser(request):
    return Parser(grammar_fn=request.param)


@pytest.mark.parametrize(
    ("hgvs_ter", "hgvs_asterisk"),
    [
        ("NP_0.1:p.Pro5_Lys6delinsLeuTer", "NP_0.1:p.Pro5_Lys6delinsLeu*"),
        ("NP_0.1:p.Lys5_Ile6insGlnSerTer", "NP_0.1:p.Lys5_Ile6insGlnSer*"),
        ("NP_0.1:p.Pro5_Lys6delinsTer", "NP_0.1:p.Pro5_Lys6delins*"),
        ("NP_0.1:p.Trp24Ter", "NP_0.1:p.Trp24*"),
        ("NP_0.1:p.Arg97ProfsTer23", "NP_0.1:p.Arg97Profs*23"),
        ("NP_0.1:p.Ter110GlnextTer17", "NP_0.1:p.*110Glnext*17"),
    ],
)
def test_asterisk_roundtrip(parser, hgvs_ter, hgvs_asterisk):
    v = parser.parse(hgvs_ter)
    assert v.format(conf=CONF) == hgvs_asterisk
    assert parser.parse(hgvs_asterisk) == v


@pytest.mark.parametrize(
    "hgvs", ["NP_0.1:p.Pro5_Lys6delinsLeu*Ser", "NP_0.1:p.Pro5_Lys6delinsLeuTerSer"]
)
def test_terminator_must_be_last(parser, hgvs):
    with pytest.raises(HGVSParseError):
        parser.parse(hgvs)
