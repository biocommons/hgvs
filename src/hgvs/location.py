"""Provides classes for dealing with the locations of HGVS variants

This module provides for Representing the location of variants in HGVS nomenclature, including:

  * integers and integer intervals (e.g., NC_012345.6:g.3403243_3403248A>C)
  * CDS positions and intervals (e.g., NM_01234.5:c.56+12_56+14delAC)
  * CDS stop coordinates (e.g., NM_01234.5:c.*13A>C)

Classes:

  * :class:`SimplePosition` -- a simple integer
  * :class:`BaseOffsetPosition` -- a position with datum, base, and offset for c. and r. coordinates
  * :class:`AAPosition` -- an amino acid position (with AA)
  * :class:`Interval` -- an interval of Positions
"""

from __future__ import annotations

import copy
from collections.abc import Mapping
from functools import total_ordering
from typing import Any, Self

import attr
from bioutils.sequences import aa1_to_aa3

import hgvs
from hgvs.enums import Datum, ValidationLevel
from hgvs.exceptions import HGVSInvalidIntervalError, HGVSUnsupportedOperationError


@attr.s(slots=True, repr=False, cmp=False)
@total_ordering
class SimplePosition:
    base = attr.ib(default=None)
    uncertain: bool = attr.ib(default=False)

    def __str__(self) -> str:
        self.validate()
        s = "?" if self.base is None else str(self.base)
        return "(" + s + ")" if self.uncertain else s

    def format(self, conf: Mapping[str, Any] | None) -> str:
        return str(self)

    def __repr__(self) -> str:
        return "{}({})".format(
            self.__class__.__name__,
            ", ".join((a.name + "=" + str(getattr(self, a.name))) for a in self.__attrs_attrs__),
        )

    @property
    def is_uncertain(self) -> bool:
        """return True if the position is marked uncertain or undefined"""
        return self.uncertain or self.base is None

    def _set_uncertain(self) -> Self:
        "mark this location as uncertain and return reference to self; this is called during parsing (see hgvs.ometa)"
        self.uncertain = True
        return self

    def validate(self) -> tuple[ValidationLevel, str | None]:
        if self.base is not None and self.base < 1:
            return (ValidationLevel.ERROR, "Position base must be >= 1")
        return (ValidationLevel.VALID, None)

    def __sub__(lhs, rhs: Self) -> int:
        if type(lhs) is not type(rhs):
            msg = "Cannot substract coordinates of different representations"
            raise TypeError(msg)
        return lhs.base - rhs.base

    def __eq__(lhs, rhs: object) -> bool:
        if type(lhs) is not type(rhs):
            msg = "Cannot compare coordinates of different representations"
            raise TypeError(msg)

        return lhs.base == rhs.base and lhs.uncertain == rhs.uncertain

    def __lt__(lhs, rhs: Self) -> bool:
        if type(lhs) is not type(rhs):
            msg = "Cannot compare coordinates of different representations"
            raise TypeError(msg)
        if lhs.uncertain or rhs.uncertain:
            msg = "Cannot compare coordinates of uncertain positions"
            raise HGVSUnsupportedOperationError(msg)

        if lhs.base is None and rhs.base is None:
            msg = "Cannot compare two positions without bases"
            raise HGVSUnsupportedOperationError(msg)

        # imprecise positions can be on both sides of an interval
        # This is weird, but because an unknown breakpoint can be expressed on both sides
        # with a ? character we need to support that both options are true
        if lhs.base is None:
            return True
        if rhs.base is None:
            return False

        return lhs.base < rhs.base


@attr.s(slots=True, repr=False, cmp=False)
@total_ordering
class BaseOffsetPosition:
    """
    Class for dealing with CDS coordinates in transcript variants.

    This class models CDS positions using a `base` coordinate, which is
    measured relative to a specified `datum` (CDS_START or CDS_END), and
    an `offset`, which is 0 for exonic positions and non-zero for intronic
    positions.  **Positions and offsets are 1-based**, with no 0, per the HGVS
    recommendations.  (If you"re using this with UTA, be aware that UTA
    uses interbase coordinates.)

    +----------+------------+-------+---------+------------------------------------------+
    | hgvs     | datum      | base  | offset  | meaning                                  |
    +==========+============+=======+=========+==========================================+
    | r.55     | SEQ_START  |   55  |      0  | RNA position 55                          |
    +----------+------------+-------+---------+------------------------------------------+
    | c.55     | CDS_START  |   55  |      0  | CDS position 55                          |
    +----------+------------+-------+---------+------------------------------------------+
    | c.55     | CDS_START  |   55  |      0  | CDS position 55                          |
    +----------+------------+-------+---------+------------------------------------------+
    | c.55+1   | CDS_START  |   55  |      1  | intronic variant +1 from boundary        |
    +----------+------------+-------+---------+------------------------------------------+
    | c.-55    | CDS_START  |  -55  |      0  | 5' UTR variant, 55 nt upstream of ATG    |
    +----------+------------+-------+---------+------------------------------------------+
    | c.1      | CDS_START  |    1  |      0  | start codon                              |
    +----------+------------+-------+---------+------------------------------------------+
    | c.1234   | CDS_START  | 1234  |      0  | stop codon (assuming CDS length is 1233) |
    +----------+------------+-------+---------+------------------------------------------+
    | c.*1     | CDS_END    |    0  |      1  | STOP + 1                                 |
    +----------+------------+-------+---------+------------------------------------------+
    | c.*55    | CDS_END    |    0  |     55  | 3' UTR variant, 55 nt after STOP         |
    +----------+------------+-------+---------+------------------------------------------+
    """

    base = attr.ib(default=None)
    offset = attr.ib(default=0)
    datum: Datum = attr.ib(default=Datum.SEQ_START)
    uncertain: bool = attr.ib(default=False)

    def validate(self) -> tuple[ValidationLevel, str | None]:
        if self.base is not None and self.base == 0:
            return (ValidationLevel.ERROR, "BaseOffsetPosition base may not be 0")
        if (
            hgvs.global_config.mapping.strict_bounds
            and self.base is not None
            and self.datum != Datum.CDS_START
            and self.base < 1
        ):
            return (
                ValidationLevel.ERROR,
                "BaseOffsetPosition base must be >=1 for datum = SEQ_START or CDS_END",
            )
        return (ValidationLevel.VALID, None)

    def _format_pos(self) -> str:
        self.validate()
        base_str = (
            "?"
            if self.base is None
            else "*" + str(self.base)
            if self.datum == Datum.CDS_END
            else str(self.base)
        )
        offset_str = (
            "+?" if self.offset is None else "" if self.offset == 0 else f"{self.offset:+d}"
        )
        pos = base_str + offset_str
        return pos

    def __str__(self) -> str:
        pos = self._format_pos()
        return "(" + pos + ")" if self.uncertain else pos

    def format(self, conf: Mapping[str, Any] | None) -> str:
        return str(self)

    def __repr__(self) -> str:
        return "{}({})".format(
            self.__class__.__name__,
            ", ".join((a.name + "=" + str(getattr(self, a.name))) for a in self.__attrs_attrs__),
        )

    def _set_uncertain(self) -> Self:
        "mark this location as uncertain and return reference to self; this is called during parsing (see hgvs.ometa)"
        self.uncertain = True
        return self

    @property
    def is_uncertain(self) -> bool:
        """return True if the position is marked uncertain or undefined"""
        return self.uncertain or self.base is None or self.offset is None

    @property
    def is_intronic(self) -> bool:
        """returns True if the variant is intronic (if the offset is None or non-zero)"""
        return self.offset is None or self.offset != 0

    def __sub__(lhs, rhs: Self) -> int:
        if type(lhs) is not type(rhs):
            msg = "Cannot substract coordinates of different representations"
            raise TypeError(msg)
        if lhs.datum != rhs.datum:
            msg = "Interval length measured from different datums is ill-defined"
            raise HGVSUnsupportedOperationError(msg)
        if lhs.base == rhs.base:
            return lhs.offset - rhs.offset
        if lhs.offset != 0 or rhs.offset != 0:
            msg = "Interval length with intronic offsets is ill-defined"
            raise HGVSUnsupportedOperationError(msg)
        straddles_zero = 1 if (lhs.base > 0 and rhs.base < 0) else 0
        return lhs.base - rhs.base - straddles_zero

    def __eq__(lhs, rhs: object) -> bool:
        if type(lhs) is not type(rhs):
            msg = "Cannot compare coordinates of different representations"
            raise TypeError(msg)

        return (
            lhs.datum == rhs.datum
            and lhs.base == rhs.base
            and lhs.offset == rhs.offset
            and lhs.uncertain == rhs.uncertain
        )

    def __lt__(lhs, rhs: Self) -> bool:
        if type(lhs) is not type(rhs):
            msg = "Cannot compare coordinates of different representations"
            raise TypeError(msg)
        if lhs.uncertain or rhs.uncertain:
            msg = "Cannot compare coordinates of uncertain positions"
            raise HGVSUnsupportedOperationError(msg)
        if lhs.datum == rhs.datum:
            if lhs.base == rhs.base:
                return lhs.offset < rhs.offset
            if not lhs.base and not rhs.base:
                return False
            if not lhs.base and rhs.base:
                return True
            if lhs.base and not rhs.base:
                return False
            if (rhs.base - lhs.base == 1 and lhs.offset > 0 and rhs.offset < 0) or (
                lhs.base - rhs.base == 1 and rhs.offset > 0 and lhs.offset < 0
            ):
                msg = "Cannot compare coordinates in the same intron with one based on end of exon and the other based on start of next exon"
                raise HGVSUnsupportedOperationError(msg)
            return lhs.base < rhs.base
        if Datum.SEQ_START in (lhs.datum, rhs.datum):
            msg = "Cannot compare coordinates of datum SEQ_START with CDS_START or CDS_END"
            raise HGVSUnsupportedOperationError(msg)
        return lhs.datum < rhs.datum


@attr.s(slots=True, repr=False, cmp=False)
class AAPosition:
    base = attr.ib(default=None)
    aa = attr.ib(default=None)
    uncertain: bool = attr.ib(default=False)

    def validate(self) -> tuple[ValidationLevel, str | None]:
        if self.base is not None and self.base != "" and self.base < 1:
            return (ValidationLevel.ERROR, "AAPosition location must be >=1")
        if self.aa is not None and len(self.aa) > 1:
            return (ValidationLevel.ERROR, "More than 1 AA associated with position")
        return (ValidationLevel.VALID, None)

    def format(self, conf: Mapping[str, Any] | None = None) -> str:
        self.validate()

        p_3_letter = hgvs.global_config.formatting.p_3_letter
        p_term_asterisk = hgvs.global_config.formatting.p_term_asterisk
        if conf and "p_3_letter" in conf and conf["p_3_letter"] is not None:
            p_3_letter = conf["p_3_letter"]
        if conf and "p_term_asterisk" in conf and conf["p_term_asterisk"] is not None:
            p_term_asterisk = conf["p_term_asterisk"]

        pos = "?" if self.base is None else str(self.base)
        if p_3_letter:
            aa = "?" if self.aa is None else aa1_to_aa3(self.aa)
            if p_term_asterisk and aa == "Ter":
                aa = "*"
        else:
            aa = "?" if self.aa is None else self.aa
        s = aa + pos
        return "(" + s + ")" if self.uncertain else s

    __str__ = format

    def __repr__(self) -> str:
        return "{}({})".format(
            self.__class__.__name__,
            ", ".join((a.name + "=" + str(getattr(self, a.name))) for a in self.__attrs_attrs__),
        )

    @property
    def pos(self) -> int | None:
        """return base, for backward compatibility"""
        return self.base

    def _set_uncertain(self) -> Self:
        "mark this location as uncertain and return reference to self; this is called during parsing (see hgvs.ometa)"
        self.uncertain = True
        return self

    @property
    def is_uncertain(self) -> bool:
        """return True if the position is marked uncertain or undefined"""
        return self.uncertain or self.base is None or self.aa is None

    def __sub__(lhs, rhs: Self) -> int:
        if type(lhs) is not type(rhs):
            msg = "Cannot substract coordinates of different representations"
            raise TypeError(msg)
        return lhs.base - rhs.base

    def __eq__(lhs, rhs: object) -> bool:
        if type(lhs) is not type(rhs):
            msg = "Cannot compare coordinates of different representations"
            raise TypeError(msg)
        if lhs.uncertain or rhs.uncertain:
            msg = "Cannot compare coordinates of uncertain positions"
            raise HGVSUnsupportedOperationError(msg)
        return lhs.base == rhs.base and lhs.aa == rhs.aa

    def __lt__(lhs, rhs: Self) -> bool:
        if type(lhs) is not type(rhs):
            msg = "Cannot compare coordinates of different representations"
            raise TypeError(msg)
        if lhs.uncertain or rhs.uncertain:
            msg = "Cannot compare coordinates of uncertain positions"
            raise HGVSUnsupportedOperationError(msg)
        return lhs.base < rhs.base

    def __gt__(lhs, rhs: Self) -> bool:
        if type(lhs) is not type(rhs):
            msg = "Cannot compare coordinates of different representations"
            raise TypeError(msg)
        if lhs.uncertain or rhs.uncertain:
            msg = "Cannot compare coordinates of uncertain positions"
            raise HGVSUnsupportedOperationError(msg)
        return lhs.base > rhs.base

    def __le__(lhs, rhs: Self) -> bool:
        if type(lhs) is not type(rhs):
            msg = "Cannot compare coordinates of different representations"
            raise TypeError(msg)
        if lhs.uncertain or rhs.uncertain:
            msg = "Cannot compare coordinates of uncertain positions"
            raise HGVSUnsupportedOperationError(msg)
        return lhs.base <= rhs.base

    def __ge__(lhs, rhs: Self) -> bool:
        if type(lhs) is not type(rhs):
            msg = "Cannot compare coordinates of different representations"
            raise TypeError(msg)
        if lhs.uncertain or rhs.uncertain:
            msg = "Cannot compare coordinates of uncertain positions"
            raise HGVSUnsupportedOperationError(msg)
        return lhs.base >= rhs.base


@attr.s(slots=True, repr=False)
class Interval:
    start = attr.ib(default=None)  # Interval or SimplePosition or BaseOffsetPosition
    end = attr.ib(default=None)  # Interval or SimplePosition or BaseOffsetPosition
    uncertain: bool = attr.ib(default=False)

    def __attrs_post_init__(self) -> None:
        if self.end is None:
            self.end = copy.deepcopy(self.start)

    def validate(self) -> tuple[ValidationLevel, str | None]:
        if self.start:
            (res, msg) = self.start.validate()
            if res != ValidationLevel.VALID:
                return (res, msg)
        if self.end:
            (res, msg) = self.end.validate()
            if res != ValidationLevel.VALID:
                return (res, msg)

        # Check start less than or equal to end
        if not self.start or not self.end:
            return (ValidationLevel.VALID, None)

        # Check for positions without base values
        if hasattr(self.start, "base") and self.start.base is None:
            return (ValidationLevel.VALID, None)
        if hasattr(self.end, "base") and self.end.base is None:
            return (ValidationLevel.VALID, None)

        # Check for intervals where start or end interval has no base
        if (
            hasattr(self.start, "start")
            and hasattr(self.start, "end")
            and (
                (hasattr(self.start.start, "base") and self.start.start.base is None)
                or (hasattr(self.start.end, "base") and self.start.end.base is None)
            )
        ):
            # start is an interval
            return (ValidationLevel.VALID, None)

        if (
            hasattr(self.end, "start")
            and hasattr(self.end, "end")
            and (
                (hasattr(self.end.start, "base") and self.end.start.base is None)
                or (hasattr(self.end.end, "base") and self.end.end.base is None)
            )
        ):
            # end is an interval
            return (ValidationLevel.VALID, None)

        try:
            in_order = self.start <= self.end
        except HGVSUnsupportedOperationError as err:
            return (ValidationLevel.WARNING, str(err))
        else:
            if in_order:
                return (ValidationLevel.VALID, None)
            return (
                ValidationLevel.ERROR,
                "base start position must be <= end position",
            )

    def format(self, conf: Mapping[str, Any] | None = None) -> str:
        if self.start is None:
            return ""
        if (self.end is None or self.start == self.end) and not self.uncertain:
            return self.start.format(conf)
        iv = self.start.format(conf)
        if self.end != self.start:
            iv = iv + "_" + self.end.format(conf)
        return "(" + iv + ")" if self.uncertain else iv

    __str__ = format

    def __repr__(self) -> str:
        return "{}({})".format(
            self.__class__.__name__,
            ", ".join((a.name + "=" + str(getattr(self, a.name))) for a in self.__attrs_attrs__),
        )

    def _set_uncertain(self) -> Self:
        "mark this interval as uncertain and return reference to self; this is called during parsing (see hgvs.ometa)"
        self.uncertain = True
        return self

    def _length(self) -> int:
        return 1 if self.end is None else self.end - self.start + 1

    @property
    def is_uncertain(self) -> bool:
        """return True if the position is marked uncertain or undefined"""
        return self.uncertain or self.start.is_uncertain or self.end.is_uncertain


@attr.s(slots=True, repr=False)
class BaseOffsetInterval(Interval):
    """BaseOffsetInterval isa Interval of BaseOffsetPositions.  The only
    additional functionality over Interval is to ensure that the datum
    of end and start are compatible.

    ``start``/``end`` are ordinarily :class:`BaseOffsetPosition` instances, but
    for uncertain ranges like ``c.(4_6)_246`` or ``c.(?_6)_(245_?)`` either side
    may itself be a (possibly degenerate) :class:`BaseOffsetInterval`, produced
    by wrapping a sub-range in parentheses during parsing.
    """

    def format(self, conf: Mapping[str, Any] | None = None) -> str:
        if self.start is None:
            return ""

        start_is_interval = isinstance(self.start, Interval)
        end_is_interval = isinstance(self.end, Interval)

        if (
            not start_is_interval
            and not end_is_interval
            and (self.end is None or self.start == self.end)
        ):
            return self.start.format(conf)

        if start_is_interval:
            s_str = self.start.format(conf)
        else:
            s = self.start._format_pos()
            s_str = f"(?_{s})" if (self.start.is_uncertain and self.start.base) else s

        if end_is_interval:
            e_str = self.end.format(conf)
        else:
            e = self.end._format_pos()
            e_str = f"({e}_?)" if (self.end.is_uncertain and self.end.base) else e

        iv = s_str + "_" + e_str
        return "(" + iv + ")" if self.uncertain else iv

    __str__ = format

    @staticmethod
    def _datum_of(pos: BaseOffsetPosition | Interval) -> Datum:
        "return the datum of a position, or of the start of a nested interval"
        return pos.start.datum if isinstance(pos, Interval) else pos.datum

    @staticmethod
    def _set_datum(pos: BaseOffsetPosition | Interval, datum: Datum) -> None:
        "set the datum of a BaseOffsetPosition, or of both ends of a nested BaseOffsetInterval"
        if isinstance(pos, Interval):
            pos.start.datum = datum
            pos.end.datum = datum
        else:
            pos.datum = datum

    def __attrs_post_init__(self) -> None:
        # chain to super() for handling of end = None
        super().__attrs_post_init__()

        # #330: In a post-ter interval like *87_91, the * binds only
        # to the start. This means that the start.datum is CDS_END,
        # but the end.datum is CDS_START (the default).
        if self._datum_of(self.start) == Datum.CDS_END:
            self._set_datum(self.end, Datum.CDS_END)
        self.check_datum()

    def check_datum(self) -> None:
        # check for valid combinations of start and end datums
        if (self._datum_of(self.start), self._datum_of(self.end)) not in [
            (Datum.SEQ_START, Datum.SEQ_START),
            (Datum.CDS_START, Datum.CDS_START),
            (Datum.CDS_START, Datum.CDS_END),
            (Datum.CDS_END, Datum.CDS_END),
        ]:
            msg = "BaseOffsetInterval start datum and end datum are incompatible"
            raise HGVSInvalidIntervalError(msg)


# <LICENSE>
# Copyright 2018 HGVS Contributors (https://github.com/biocommons/hgvs)
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
# </LICENSE>
