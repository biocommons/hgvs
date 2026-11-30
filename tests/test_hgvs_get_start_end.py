import pytest

from hgvs.exceptions import HGVSInvalidVariantError
from hgvs.location import Interval, SimplePosition
from hgvs.utils.position import get_start_end


def test_strict_get_start_end_uses_known_outer_bounds():
    start = Interval(SimplePosition(5), SimplePosition(10))
    end = Interval(SimplePosition(20), SimplePosition(25))
    position = Interval(start, end)
    assert get_start_end(position, strict=True) == (start.start, end.end)


@pytest.mark.parametrize("unknown_start", [False, True])
def test_strict_get_start_end_rejects_unknown_outer_bounds(parser, unknown_start):
    position = "(?_10)_(20_25)" if unknown_start else "(5_10)_(20_?)"
    variant = parser.parse_hgvs_variant(f"NC_000001.11:g.{position}del")

    expected = (10, 25) if unknown_start else (5, 20)
    assert tuple(bound.base for bound in get_start_end(variant)) == expected
    assert tuple(bound.base for bound in get_start_end(variant, outer_confidence=False)) == (10, 20)
    assert tuple(
        bound.base for bound in get_start_end(variant, outer_confidence=False, strict=True)
    ) == (10, 20)
    bound = "start" if unknown_start else "end"
    with pytest.raises(HGVSInvalidVariantError, match=f"outer confidence {bound}"):
        get_start_end(variant, strict=True)
