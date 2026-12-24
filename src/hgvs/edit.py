"""Representation of edit operations in HGVS variants

NARefAlt and AARefAlt are abstractions of several major variant
types.  They are distinguished by whether the ref and alt elements
of the structure.  The HGVS grammar for NA and AA are subtly
different (e.g., the ref AA in a protein substitution is part of the
location).

"""

from __future__ import annotations

import abc
from collections.abc import Mapping
from typing import Any, Self

import attr
from bioutils.sequences import aa1_to_aa3, aa_to_aa1

import hgvs
from hgvs.exceptions import HGVSError, HGVSUnsupportedOperationError


@attr.s(slots=True)
class Edit(abc.ABC):
    def format(self, conf: Mapping[str, Any] | None = None) -> str:
        return str(self)

    def _format_config_na(self, conf: Mapping[str, Any] | None = None) -> int | None:
        max_ref_length = hgvs.global_config.formatting.max_ref_length
        if conf and "max_ref_length" in conf:
            max_ref_length = conf["max_ref_length"]
        return max_ref_length

    def _format_config_aa(self, conf: Mapping[str, Any] | None = None) -> tuple[bool, bool, bool]:
        p_3_letter = hgvs.global_config.formatting.p_3_letter
        p_term_asterisk = hgvs.global_config.formatting.p_term_asterisk
        p_init_met = hgvs.global_config.formatting.p_init_met

        if conf and "p_3_letter" in conf and conf["p_3_letter"] is not None:
            p_3_letter = conf["p_3_letter"]
        if conf and "p_term_asterisk" in conf and conf["p_term_asterisk"] is not None:
            p_term_asterisk = conf["p_term_asterisk"]
        if conf and "p_init_met" in conf and conf["p_init_met"] is not None:
            p_init_met = conf["p_init_met"]
        return p_3_letter, p_term_asterisk, p_init_met

    def _del_ins_lengths(self, ilen: int) -> tuple[int, int]:
        msg = "internal function _del_ins_lengths not implemented for this variant type"
        raise HGVSUnsupportedOperationError(msg)

    @property
    @abc.abstractmethod
    def type(self) -> str:
        """return the type of this Edit"""


@attr.s(slots=True)
class NARefAlt(Edit):
    """
    represents substitutions, deletions, insertions, and indels.

    :ivar ref: reference sequence or length
    :ivar alt: alternate sequence
    :ivar uncertain: boolean indicating whether the variant is uncertain/undetermined
    """

    ref = attr.ib(default=None)
    alt = attr.ib(default=None)
    uncertain: bool = attr.ib(default=False)

    @property
    def ref_s(self) -> str | None:
        """
        returns a string representing the ref sequence, if it is not None and smells like a sequence

        >>> NARefAlt("ACGT").ref_s
        u'ACGT'
        >>> NARefAlt("7").ref_s
        >>> NARefAlt(7).ref_s

        """
        return (
            self.ref
            if (isinstance(self.ref, str) and self.ref and self.ref[0] in "ACGTUN")
            else None
        )

    @property
    def ref_n(self) -> int | None:
        """
        returns an integer, either from the `ref` instance variable if it's a number, or the length of
        ref if it's a string, or None otherwise

        >>> NARefAlt("ACGT").ref_n
        4
        >>> NARefAlt("7").ref_n
        7
        >>> NARefAlt(7).ref_n
        7

        """
        try:
            return int(self.ref)
        except ValueError:
            return len(self.ref) if self.ref else None

    def format(self, conf: Mapping[str, Any] | None = None) -> str:
        if self.ref is None and self.alt is None:
            msg = "RefAlt: ref and alt sequences are both undefined"
            raise HGVSError(msg)

        max_ref_length = self._format_config_na(conf)

        if max_ref_length is not None:
            ref = self.ref_s
            if ref is None or len(ref) > max_ref_length:
                ref = ""
        else:
            ref = self.ref

        # subst and delins
        if self.ref is not None and self.alt is not None:
            if self.ref == self.alt:
                s = f"{ref}="
            elif (
                len(self.alt) == 1 and len(self.ref) == 1 and not self.ref.isdigit()
            ):  # don't turn del5insT into 5>T
                s = f"{self.ref}>{self.alt}"
            else:
                s = f"del{ref}ins{self.alt}"
        # del case
        elif self.ref is not None:
            s = f"del{ref}"

        # ins case
        else:  # self.alt is not None
            s = f"ins{self.alt}"

        return "(" + s + ")" if self.uncertain else s

    __str__ = format

    def _set_uncertain(self) -> Self:
        """sets the uncertain flag to True; used primarily by the HGVS grammar

        :returns: self
        """
        self.uncertain = True
        return self

    @property
    def type(self) -> str:
        """return the type of this Edit

        :returns: edit type (str)
        """
        if self.ref is not None and self.alt is not None:
            if self.ref == self.alt:
                edit_type = "identity"
            elif len(self.alt) == 1 and len(self.ref) == 1 and not self.ref.isdigit():
                edit_type = "sub"
            else:
                edit_type = "delins"
        elif self.ref is not None:
            edit_type = "del"
        else:
            edit_type = "ins"
        return edit_type

    def _del_ins_lengths(self, ilen: int) -> tuple[int, int]:
        """returns (del_len, ins_len).
        Unspecified ref or alt returns None for del_len or ins_len respectively.
        """
        if self.ref == self.alt:
            del_len = ins_len = 0
        else:
            del_len = 0 if self.ref is None else ilen
            ins_len = 0 if self.alt is None else len(self.alt)
        return (del_len, ins_len)


@attr.s(slots=True)
class AARefAlt(Edit):
    ref = attr.ib(default=None)
    alt = attr.ib(default=None)
    uncertain: bool = attr.ib(default=False)
    init_met: bool = attr.ib(default=False)

    def __attrs_post_init__(self) -> None:
        self.ref = aa_to_aa1(self.ref)
        self.alt = aa_to_aa1(self.alt)

    @property
    def ref_n(self) -> int | None:
        """
        returns the number of amino acids in `ref`, or None if `ref` is unspecified.

        Unlike `NARefAlt.ref_n`, a numeric `ref` is not supported: protein syntax
        has no counted deletion (e.g. `del5`), so `ref` is always a sequence.

        >>> AARefAlt("KLM").ref_n
        3
        >>> AARefAlt("").ref_n
        >>> AARefAlt(None).ref_n

        """
        return len(self.ref) if self.ref else None

    def format(self, conf: Mapping[str, Any] | None = None) -> str:
        if self.ref is None and self.alt is None:
            # raise HGVSError("RefAlt: ref and alt sequences are both undefined")
            return "="

        p_3_letter, p_term_asterisk, p_init_met = self._format_config_aa(conf)

        if self.init_met and p_init_met:
            s = "Met1?" if p_3_letter else "M1?"
        elif self.init_met and not p_init_met:
            s = "?"
        # subst and delins
        elif self.ref is not None and self.alt is not None:
            if self.ref == self.alt:
                if p_3_letter:
                    s = f"{aa1_to_aa3(self.ref)}="
                    if p_term_asterisk and s == "Ter=":
                        s = "*="
                else:
                    s = f"{self.ref}="
            elif len(self.ref) == 1 and len(self.alt) == 1:
                if p_3_letter:
                    s = aa1_to_aa3(self.alt)
                    if p_term_asterisk and s == "Ter":
                        s = "*"
                else:
                    s = self.alt
            elif p_3_letter:
                alt = aa1_to_aa3(self.alt)
                if p_term_asterisk:
                    alt = alt.replace("Ter", "*")
                s = f"delins{alt}"
            else:
                s = f"delins{self.alt}"

        # del case
        elif self.ref is not None and self.alt is None:
            s = "del"

        # ins case
        elif self.ref is None and self.alt is not None:
            if p_3_letter:
                alt = aa1_to_aa3(self.alt)
                if p_term_asterisk:
                    alt = alt.replace("Ter", "*")
                s = f"ins{alt}"
            else:
                s = f"ins{self.alt}"

        else:
            msg = "Should not be here"
            raise RuntimeError(msg)

        return "(" + s + ")" if self.uncertain else s

    __str__ = format

    def _set_uncertain(self) -> Self:
        """sets the uncertain flag to True; used primarily by the HGVS grammar

        :returns: self
        """
        self.uncertain = True
        return self

    @property
    def type(self) -> str:
        """return the type of this Edit

        :returns: edit type (str)
        """
        if self.ref is not None and self.alt is not None:
            if self.ref == self.alt:
                edit_type = "identity"
            elif len(self.ref) == 1 and len(self.alt) == 1:
                edit_type = "sub"
            else:
                edit_type = "delins"
        elif self.ref is not None and self.alt is None:
            edit_type = "del"
        elif self.ref is None and self.alt is not None:
            edit_type = "ins"
        return edit_type

    def _del_ins_lengths(self, ilen: int) -> tuple[int, int]:
        """returns (del_len, ins_len).
        Unspecified ref or alt returns None for del_len or ins_len respectively.
        """
        if self.ref == self.alt:
            del_len = ins_len = 0
        else:
            del_len = 0 if (self.ref is None or self.alt == "") else ilen
            ins_len = 0 if self.alt is None else len(self.alt)
        return (del_len, ins_len)


@attr.s(slots=True)
class AASub(AARefAlt):
    def format(self, conf: Mapping[str, Any] | None = None) -> str:
        p_3_letter, p_term_asterisk, _p_init_met = self._format_config_aa(conf)

        if p_3_letter:
            s = aa1_to_aa3(self.alt) if self.alt != "?" else self.alt
            if p_term_asterisk and s == "Ter":
                s = "*"
        else:
            s = self.alt
        return "(" + s + ")" if self.uncertain else s

    __str__ = format

    @property
    def type(self) -> str:
        """return the type of this Edit

        :returns: edit type (str)
        """
        return "sub"


@attr.s(slots=True)
class AAFs(Edit):
    ref = attr.ib(default=None)
    alt = attr.ib(default=None)
    length = attr.ib(default=None)
    uncertain: bool = attr.ib(default=False)

    def __attrs_post_init__(self) -> None:
        self.ref = aa_to_aa1(self.ref)
        self.alt = aa_to_aa1(self.alt)

    def format(self, conf: Mapping[str, Any] | None = None) -> str:
        p_3_letter, p_term_asterisk, _p_init_met = self._format_config_aa(conf)

        st_length = self.length or ""
        if p_3_letter:
            if p_term_asterisk:
                s = f"{aa1_to_aa3(self.alt)}fs*{st_length}"
            else:
                s = f"{aa1_to_aa3(self.alt)}fsTer{st_length}"
        else:
            s = f"{self.alt}fs*{st_length}"
        return "(" + s + ")" if self.uncertain else s

    __str__ = format

    def _set_uncertain(self) -> Self:
        """sets the uncertain flag to True; used primarily by the HGVS grammar

        :returns: self
        """
        self.uncertain = True
        return self

    @property
    def type(self) -> str:
        """return the type of this Edit

        :returns: edit type (str)
        """
        return "fs"


@attr.s(slots=True)
class AAExt(Edit):
    ref = attr.ib(default=None)
    alt = attr.ib(default=None)
    aaterm = attr.ib(default=None)
    length = attr.ib(default=None)
    uncertain: bool = attr.ib(default=False)

    def __attrs_post_init__(self) -> None:
        self.ref = aa_to_aa1(self.ref)
        self.alt = aa_to_aa1(self.alt)
        self.aaterm = aa_to_aa1(self.aaterm)

    def format(self, conf: Mapping[str, Any] | None = None) -> str:
        p_3_letter, p_term_asterisk, _p_init_met = self._format_config_aa(conf)

        st_alt = self.alt or ""
        st_length = self.length or ""

        # HGVS nomenclature spec 21.1.3 (protein extension):
        # * N-terminal extensions are described as "Met1ext-5": aaterm is not
        #   part of the syntax (this supersedes the legacy "Met1extMet-5"
        #   form), so it is never embedded in the description.
        # * C-terminal extensions are described as "Ter110GlnextTer17", i.e.
        #   {aa replacing the stop codon}extTer{extension length}.  A
        #   multi-residue aaterm (a tail sequence such as "LG*") is therefore
        #   reduced to its first residue (the aa replacing the stop codon,
        #   used when alt is unset) and its last residue (the new terminator).
        if isinstance(self.length, int) and self.length < 0:
            st_aaterm = ""
        else:
            st_aaterm = self.aaterm or ""
            if len(st_aaterm) > 1:
                if not st_alt:
                    st_alt = st_aaterm[0]
                st_aaterm = st_aaterm[-1]

        if p_3_letter:
            st_alt = aa1_to_aa3(st_alt)
            st_aaterm = aa1_to_aa3(st_aaterm)
            if p_term_asterisk and st_alt == "Ter":
                st_alt = "*"
            if p_term_asterisk and st_aaterm == "Ter":
                st_aaterm = "*"

        s = f"{st_alt}ext{st_aaterm}{st_length}"
        return "(" + s + ")" if self.uncertain else s

    __str__ = format

    def _set_uncertain(self) -> Self:
        """sets the uncertain flag to True; used primarily by the HGVS grammar

        :returns: self
        """
        self.uncertain = True
        return self

    @property
    def type(self) -> str:
        """return the type of this Edit

        :returns: edit type (str)
        """
        return "ext"

    def _del_ins_lengths(self, ilen: int) -> tuple[int, int]:
        """returns (del_len, ins_len).
        Unspecified ref or alt returns None for del_len or ins_len respectively.
        """
        return (0, abs(self.length))


@attr.s(slots=True)
class Dup(Edit):
    ref = attr.ib(default=None)
    uncertain: bool = attr.ib(default=False)

    def format(self, conf: Mapping[str, Any] | None = None) -> str:
        max_ref_length = self._format_config_na(conf)
        if max_ref_length is not None:
            ref = self.ref_s
            if ref is None or len(ref) > max_ref_length:
                ref = ""
        else:
            ref = self.ref
        return "dup" + (ref or "")

    __str__ = format

    @property
    def ref_s(self) -> str | None:
        """
        returns a string representing the ref sequence, if it is not None and smells like a sequence
        """
        return (
            self.ref
            if (isinstance(self.ref, str) and self.ref and self.ref[0] in "ACGTUN")
            else None
        )

    def _set_uncertain(self) -> Self:
        """sets the uncertain flag to True; used primarily by the HGVS grammar

        :returns: self
        """
        self.uncertain = True
        return self

    @property
    def type(self) -> str:
        """return the type of this Edit

        :returns: edit type (str)
        """
        return "dup"

    def _del_ins_lengths(self, ilen: int) -> tuple[int, int]:
        """returns (del_len, ins_len).
        Unspecified ref or alt returns None for del_len or ins_len respectively.
        """
        if self.ref is not None and self.ref != "" and len(self.ref) != ilen:
            msg = f"Dup ref length ({len(self.ref)}) does not match interval length ({ilen})"
            raise HGVSError(msg)
        return (0, ilen)


@attr.s(slots=True)
class Repeat(Edit):
    ref = attr.ib(default=None)
    min = attr.ib(default=None)
    max = attr.ib(default=None)
    uncertain: bool = attr.ib(default=False)

    def format(self, conf: Mapping[str, Any] | None = None) -> str:
        if self.min > self.max:
            msg = "Repeat min count must be less than or equal to max count"
            raise HGVSError(msg)
        max_ref_length = self._format_config_na(conf)
        ref = self.ref
        if max_ref_length is not None and (ref is None or len(ref) > max_ref_length):
            ref = ""
        if self.min == self.max:
            return f"{ref}[{self.min}]"
        return f"{ref}({self.min}_{self.max})"

    __str__ = format

    def _set_uncertain(self) -> Self:
        """sets the uncertain flag to True; used primarily by the HGVS grammar

        :returns: self
        """
        self.uncertain = True
        return self

    @property
    def type(self) -> str:
        """return the type of this Edit

        :returns: edit type (str)
        """
        return "repeat"


@attr.s(slots=True)
class NACopy(Edit):
    """Represent copy number variants (Invitae-specific use)

    This class is intended for Invitae use only and does not represent
    a standard HGVS concept. The class may be changed, moved, or
    removed without notice.

    """

    copy = attr.ib(default=None)
    uncertain: bool = attr.ib(default=False)

    def __str__(self) -> str:
        s = f"copy{self.copy}"
        return "(" + s + ")" if self.uncertain else s

    def _set_uncertain(self) -> Self:
        """sets the uncertain flag to True; used primarily by the HGVS grammar

        :returns: self
        """
        self.uncertain = True
        return self

    @property
    def type(self) -> str:
        """return the type of this Edit

        :returns: edit type (str)
        """
        return "copy"

    def _del_ins_lengths(self, ilen: int) -> tuple[int, int]:
        """returns (del_len, ins_len).
        Unspecified ref or alt returns None for del_len or ins_len respectively.
        """
        return (0, ilen * self.copy)


@attr.s(slots=True)
class Inv(Edit):
    """Inversion"""

    ref = attr.ib(default=None)
    uncertain: bool = attr.ib(default=False)

    def __str__(self) -> str:
        return "inv"

    def _set_uncertain(self) -> Self:
        """sets the uncertain flag to True; used primarily by the HGVS grammar

        :returns: self
        """
        self.uncertain = True
        return self

    @property
    def ref_s(self) -> str | None:
        return (
            self.ref
            if (isinstance(self.ref, str) and self.ref and self.ref[0] in "ACGTUN")
            else None
        )

    @property
    def ref_n(self) -> int | None:
        """
        returns an integer, either from the `seq` instance variable if it's a number,
        or None otherwise
        """
        try:
            return int(self.ref)
        except ValueError:
            return None

    @property
    def type(self) -> str:
        """return the type of this Edit

        :returns: edit type (str)
        """
        return "inv"

    def _del_ins_lengths(self, ilen: int) -> tuple[int, int]:
        """returns (del_len, ins_len).
        Unspecified ref or alt returns None for del_len or ins_len respectively.
        """
        return (ilen, ilen)


@attr.s(slots=True)
class Conv(Edit):
    """Conversion"""

    from_ac = attr.ib(default=None)
    from_type = attr.ib(default=None)
    from_pos = attr.ib(default=None)
    uncertain: bool = attr.ib(default=False)

    def __str__(self) -> str:
        if self.from_ac and self.from_type and self.from_pos:
            s = f"con{self.from_ac}:{self.from_type}.{self.from_pos}"
        else:
            s = "con"
        return "(" + s + ")" if self.uncertain else s

    def _set_uncertain(self) -> Self:
        """sets the uncertain flag to True; used primarily by the HGVS grammar

        :returns: self
        """
        self.uncertain = True
        return self

    @property
    def type(self) -> str:
        """return the type of this Edit

        :returns: edit type (str)
        """
        return "con"


if __name__ == "__main__":
    import doctest

    doctest.testmod()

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
