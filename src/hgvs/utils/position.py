"""Shared position handling functions for HGVS."""

from __future__ import annotations

from typing import TYPE_CHECKING, cast, overload

import hgvs.location

if TYPE_CHECKING:
    from hgvs.location import BaseOffsetPosition, Interval, SimplePosition
    from hgvs.sequencevariant import SequenceVariant


@overload
def get_start_end(
    var: Interval | SimplePosition | BaseOffsetPosition, outer_confidence: bool = True
) -> tuple[SimplePosition | BaseOffsetPosition, SimplePosition | BaseOffsetPosition]:
    """Return the nucleotide positions of an interval or a single position."""


@overload
def get_start_end(
    var: SequenceVariant, outer_confidence: bool = True
) -> tuple[
    SimplePosition | BaseOffsetPosition | int | None,
    SimplePosition | BaseOffsetPosition | int | None,
]:
    """Return variant endpoints, amino acid bases, or missing positions."""


def get_start_end(
    var: SequenceVariant | Interval | SimplePosition | BaseOffsetPosition,
    outer_confidence: bool = True,
) -> tuple[
    SimplePosition | BaseOffsetPosition | int | None,
    SimplePosition | BaseOffsetPosition | int | None,
]:
    """Get start and end positions from a variant or interval.

    This function handles all position types (SimplePosition, BaseOffsetPosition,
    Interval, BaseOffsetInterval) and returns the appropriate start and end positions.
    Amino acid intervals yield integer bases. Variants without a position edit yield two None values.

    By default we return the outer confidence positions. However, if that position
    does not have a base, we return the inner confidence positions.

    TODO: add a new optional parameter that allows to define the strictness of the returned positions.
    The current behavior is more alike to an "auto" mode, since we might fall back to the inner confidence positions
    if the outer confidence positions do not have a base. A potential "strict" mode would only return the outer confidence positions,
    and raise an error if the outer confidence positions do not have a base.

    Args:
        var: A variant object with posedit.pos attribute, or an Interval object
        outer_confidence: If True, return the outer confidence positions, otherwise return the inner confidence positions

    Returns:
        The start and end positions, amino acid bases, or two None values.
    """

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


def _nucleotide_positions(
    var: SequenceVariant, outer_confidence: bool = True
) -> tuple[SimplePosition | BaseOffsetPosition, SimplePosition | BaseOffsetPosition]:
    """Extract the endpoints of a positioned nucleotide variant.

    :param var: A nucleotide variant with a position edit and a known interval.
    :param outer_confidence: Prefer the outer endpoints of uncertain intervals.
    :return: The two nucleotide positions.
    """
    # Only protein intervals and variants without a position edit yield integers or None.
    return cast(
        "tuple[SimplePosition | BaseOffsetPosition, SimplePosition | BaseOffsetPosition]",
        get_start_end(var, outer_confidence),
    )


def get_start_end_interbase(
    pos: Interval,
    outer_confidence: bool = True,
) -> tuple[int, int]:
    """Get interbase coordinates from an interval.

    For uncertain positions, use the more confident boundary.

    Args:
        pos: An interval with start and end positions.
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
