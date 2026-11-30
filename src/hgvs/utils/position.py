"""Shared position handling functions for HGVS."""

import hgvs.location
from hgvs.exceptions import HGVSInvalidVariantError


def _get_known_outer_positions(var):
    position = var
    if not isinstance(
        var,
        hgvs.location.Interval | hgvs.location.SimplePosition | hgvs.location.BaseOffsetPosition,
    ):
        position = None if var.posedit is None else var.posedit.pos
    start = end = position
    while isinstance(start, hgvs.location.Interval):
        start = start.start
    while isinstance(end, hgvs.location.Interval):
        end = end.end
    for name, bound in (("start", start), ("end", end)):
        if bound is None or bound.base is None:
            msg = f"The outer confidence {name} position has no known base"
            raise HGVSInvalidVariantError(msg)
    if isinstance(start, hgvs.location.AAPosition) and isinstance(end, hgvs.location.AAPosition):
        return start.base, end.base
    return start, end


def get_start_end(
    var, outer_confidence=True, *, strict: bool = False
) -> tuple[
    hgvs.location.SimplePosition | hgvs.location.BaseOffsetPosition,
    hgvs.location.SimplePosition | hgvs.location.BaseOffsetPosition,
]:
    """Get start and end positions from a variant or interval.

    This function handles all position types (SimplePosition, BaseOffsetPosition,
    Interval, BaseOffsetInterval) and returns the appropriate start and end positions.
    It can be expected that the returned positions have a base and an uncertain property.

    By default we return the outer confidence positions. However, if that position
    does not have a base, we return the inner confidence positions.

    Args:
        var: A variant object with posedit.pos attribute, or an Interval object
        outer_confidence: If True, return the outer confidence positions, otherwise return the inner confidence positions
        strict: When outer_confidence is True, require a known base for each outer position.

    Raises:
        HGVSInvalidVariantError: A strict outer position has no known base.

    Returns:
        tuple: (start_position, end_position) where positions can be SimplePosition or BaseOffsetPosition
    """
    if strict and outer_confidence:
        return _get_known_outer_positions(var)

    # Handle Interval objects directly
    if isinstance(var, hgvs.location.Interval):
        s = var.start
        e = var.end
        if not isinstance(s, hgvs.location.SimplePosition | hgvs.location.BaseOffsetPosition):
            s = s.start if outer_confidence and not s.start.base is not None else s.end
        if not isinstance(e, hgvs.location.SimplePosition | hgvs.location.BaseOffsetPosition):
            e = e.end if outer_confidence and not e.end.base is not None else e.start
        return s, e

    # Handle position objects directly
    if isinstance(var, hgvs.location.SimplePosition | hgvs.location.BaseOffsetPosition):
        return var, var

    # if there is no posedit, return None, all steps below this would fail
    if var.posedit is None:
        return None, None

    # Handle variants with posedit
    pos = var.posedit.pos

    if isinstance(pos, hgvs.location.SimplePosition):
        return pos, pos
    if isinstance(pos, hgvs.location.Interval):
        s = pos.start
        e = pos.end

        if isinstance(s, hgvs.location.AAPosition) and isinstance(e, hgvs.location.AAPosition):
            s = s.base
            e = e.base
            return s, e

        if not isinstance(s, hgvs.location.SimplePosition | hgvs.location.BaseOffsetPosition):
            orig_s = s

            s = s.start if outer_confidence and s.start.base is not None else s.end
            if s.is_uncertain:
                s = orig_s.end

        if not isinstance(e, hgvs.location.SimplePosition | hgvs.location.BaseOffsetPosition):
            orig_e = e
            e = e.end if outer_confidence and e.end.base is not None else e.start
            if e.is_uncertain:
                e = orig_e.start
        return s, e
    # BaseOffsetPosition
    return pos, pos


def get_start_end_interbase(
    pos: hgvs.location.BaseOffsetPosition | hgvs.location.Interval,
    outer_confidence=True,
) -> tuple[int, int]:
    """Get start and end integer positions from a SequenceVariant.

    This function extracts integer positions from a SequenceVariant, handling uncertain positions
    and intervals. For uncertain positions, it uses the more confident boundary.

    Args:
        var: A SequenceVariant object
        outer_confidence: If True, return the outer confidence positions, otherwise return the inner confidence positions

    Returns:
        tuple: (start_int, end_int) where both are integer positions (0-based)
    """

    # Handle start position
    if pos.start.uncertain:
        # For uncertain start, use the more confident boundary
        if isinstance(pos.start, hgvs.location.Interval):
            if outer_confidence and pos.start.start.base is not None:
                seq_start = pos.start.start.base - 1
            else:
                seq_start = pos.start.end.base - 1
        else:
            seq_start = pos.start.base - 1
    elif isinstance(pos.start, hgvs.location.Interval):
        # For certain start, use the start boundary
        seq_start = pos.start.start.base - 1 if outer_confidence else pos.start.end.base - 1
    else:
        seq_start = pos.start.base - 1

    # Handle end position
    if pos.end.uncertain:
        # For uncertain end, use the more confident boundary
        if isinstance(pos.end, hgvs.location.Interval):
            if outer_confidence and pos.end.end.base is not None:
                seq_end = pos.end.end.base
            else:
                seq_end = pos.end.start.base
        else:
            seq_end = pos.end.base
    elif isinstance(pos.end, hgvs.location.Interval):
        # For certain end, use the end boundary
        seq_end = pos.end.end.base if outer_confidence else pos.end.start.base
    else:
        seq_end = pos.end.base

    return seq_start, seq_end
