import pytest

from hgvs.parsers import Parser


@pytest.mark.parametrize(
    ("text", "expected"),
    [
        ("NC_000001.10:g.(11_15)_(20_22)dup", True),
        ("NC_000001.10:g.(11_15)_20del", True),
        ("NC_000001.10:g.11_20del", False),
        ("NM_000001.1:c.(?_6)_(245_?)del", True),
        ("NP_000000.1:p.?", True),
        ("NP_000000.1:p.(Gly2Ala)", True),
        ("NP_000000.1:p.=", False),
    ],
)
def test_variant_uncertainty(text, expected):
    variant = Parser().parse(text)
    assert variant.is_uncertain is expected
    assert str(variant) == text


def test_edit_uncertainty():
    variant = Parser().parse("NC_000001.10:g.11_20del")
    variant.posedit.edit.uncertain = True
    assert variant.is_uncertain is True
