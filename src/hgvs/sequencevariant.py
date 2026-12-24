"""represents simple sequence-based variants"""

from __future__ import annotations

from collections.abc import Mapping
from typing import TYPE_CHECKING, Any, Self

import attr

import hgvs.variantmapper
from hgvs.enums import ValidationLevel
from hgvs.utils.validation import validate_type_ac_pair

if TYPE_CHECKING:
    from hgvs.dataproviders.interface import Interface


@attr.s(slots=True, repr=False)
class SequenceVariant:
    """
    represents a basic HGVS variant.  The only requirement is that each
    component can be stringified; for example, passing pos as either a string
    or an hgvs.location.CDSInterval (for example) are both intended uses
    """

    ac: str | None = attr.ib()
    type: str = attr.ib()
    posedit = attr.ib()
    gene: str | None = attr.ib(default=None)

    def require_ac(self) -> str:
        """Return the accession for an operation that needs a reference sequence.

        :return: The sequence accession.
        :raises ValueError: If the variant was parsed without an accession.
        """
        if self.ac is None:
            msg = "A sequence accession is required"
            raise ValueError(msg)

        return self.ac

    @property
    def is_uncertain(self) -> bool:
        """Whether the variant or any of its components are uncertain.

        This includes uncertainty in the position and edit even when
        the PosEdit's own bracket-formatting flag is false.
        """
        if self.posedit is None:
            return True  # e.g. p.?
        pos = getattr(self.posedit, "pos", None)
        edit = getattr(self.posedit, "edit", None)
        return bool(
            getattr(self.posedit, "uncertain", False)
            or getattr(pos, "is_uncertain", False)
            or getattr(edit, "uncertain", False)
        )

    def format(self, conf: Mapping[str, Any] | None = None) -> str:
        """Formatting the stringification of sequence variants

        :param conf: a dict comprises formatting options. None is to use global settings.

        See :class:`hgvs.config`.
        """

        if self.ac:
            ref = self.ac
            if self.gene:
                ref += "(" + self.gene + ")"
            ref += ":"
        else:
            ref = ""

        posedit = self.posedit.format(conf) if self.posedit is not None else "?"
        typo = f"{self.type}.{posedit}"

        return ref + typo

    __str__ = format

    def __repr__(self) -> str:
        return "{}({})".format(
            self.__class__.__name__,
            ", ".join((a.name + "=" + str(getattr(self, a.name))) for a in self.__attrs_attrs__),
        )

    def fill_ref(
        self,
        hdp: Interface,
        alt_ac: str | None = None,
        alt_aln_method: str = hgvs.global_config.mapping.alt_aln_method,
    ) -> Self:
        # TODO: Refactor. SVs should not operate on themselves when
        # external resources are required
        # replace_reference should be moved outside function
        vm = hgvs.variantmapper.VariantMapper(hdp)
        edit_type = None
        if isinstance(self.posedit, hgvs.posedit.PosEdit) and isinstance(
            self.posedit.edit, hgvs.edit.Edit
        ):
            edit_type = self.posedit.edit.type
        if (
            edit_type in ["del", "delins", "identity", "dup", "repeat"]
            and self.posedit.edit.ref_s is None
        ):
            vm._replace_reference(self, alt_ac=alt_ac, alt_aln_method=alt_aln_method)
        if edit_type == "identity" and isinstance(self.posedit.edit, hgvs.edit.NARefAlt):
            self.posedit.edit.alt = self.posedit.edit.ref
        return self

    def validate(self) -> tuple[ValidationLevel, str | None]:
        (res, msg) = (ValidationLevel.VALID, None)
        if self.ac and self.type:
            (res, msg) = validate_type_ac_pair(self.type, self.ac)
            if res == ValidationLevel.ERROR:
                return (res, msg)
        if self.posedit is None:
            return (res, msg)
        (pe_res, pe_msg) = self.posedit.validate()
        if pe_res == ValidationLevel.VALID:
            return (res, msg)
        return (pe_res, pe_msg)


# <LICENSE>
# Copyright 2023 HGVS Contributors (https://github.com/biocommons/hgvs)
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
