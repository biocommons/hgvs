"""implements validation of hgvs variants"""

from __future__ import annotations

import logging
from typing import TYPE_CHECKING

import hgvs
import hgvs.edit
import hgvs.variantmapper
from hgvs.enums import Datum, ValidationLevel
from hgvs.exceptions import HGVSInvalidVariantError
from hgvs.utils.position import _nucleotide_positions, get_start_end

if TYPE_CHECKING:
    from hgvs.dataproviders.interface import Interface
    from hgvs.sequencevariant import SequenceVariant

SEQ_ERROR_MSG = (
    "Variant reference ({var_ref_seq}) does not agree with reference sequence ({ref_seq})"
)
CDS_BOUND_ERROR_MSG = "Variant is outside CDS bounds (CDS length : {cds_length})"
TX_BOUND_ERROR_MSG = "Variant is outside the transcript bounds"

BASE_OFFSET_COORD_TYPES = "cnr"
SIMPLE_COORD_TYPES = "gmp"


_logger = logging.getLogger(__name__)


class Validator:
    """invoke intrinsic and extrinsic validation"""

    def __init__(self, hdp: Interface, strict: bool = hgvs.global_config.validator.strict) -> None:
        self.strict = strict
        self._ivr = IntrinsicValidator(strict)
        self._evr = ExtrinsicValidator(hdp, strict)

    def validate(self, var: SequenceVariant, strict: bool | None = None) -> bool:
        if strict is None:
            strict = self.strict
        return self._ivr.validate(var, strict) and self._evr.validate(var, strict)


class IntrinsicValidator:
    """
    Attempts to determine if the HGVS name is internally consistent

    """

    def __init__(self, strict: bool = hgvs.global_config.validator.strict) -> None:
        self.strict = strict

    def validate(self, var: SequenceVariant, strict: bool | None = None) -> bool:
        if not isinstance(var, hgvs.sequencevariant.SequenceVariant):
            type_msg = "variant must be a parsed HGVS sequence variant object"
            raise TypeError(type_msg)
        if strict is None:
            strict = self.strict
        fail_level = ValidationLevel.WARNING if strict else ValidationLevel.ERROR
        (res, msg) = var.validate()
        if res >= fail_level:
            raise HGVSInvalidVariantError(msg)
        return True


class ExtrinsicValidator:
    """
    Attempts to determine if the HGVS name validates against external data sources
    """

    def __init__(self, hdp: Interface, strict: bool = hgvs.global_config.validator.strict) -> None:
        self.strict = strict
        self.hdp = hdp
        self.vm = hgvs.variantmapper.VariantMapper(self.hdp, prevalidation_level=None)

    def validate(self, var: SequenceVariant, strict: bool | None = None) -> bool:
        if not isinstance(var, hgvs.sequencevariant.SequenceVariant):
            type_msg = "variant must be a parsed HGVS sequence variant object"
            raise TypeError(type_msg)
        if strict is None:
            strict = self.strict
        fail_level = ValidationLevel.WARNING if strict else ValidationLevel.ERROR

        var_n = None
        if var.type == "n":
            var_n = var
        elif var.type == "c":
            var_n = self.vm.c_to_n(var)

        if var_n is not None:
            res, msg = self._n_within_transcript_bounds(var_n)
            if res != ValidationLevel.VALID:
                if hgvs.global_config.mapping.strict_bounds:
                    raise HGVSInvalidVariantError(msg)
                _logger.warning(
                    "%s: Variant outside transcript bounds; no validation provided", var
                )
                return True  # no other checking performed

        res, msg = self._c_within_cds_bound(var)
        if res >= fail_level:
            raise HGVSInvalidVariantError(msg)

        res, msg = self._ref_is_valid(var)
        if res >= fail_level:
            raise HGVSInvalidVariantError(msg)

        return True

    def _ref_is_valid(self, var: SequenceVariant) -> tuple[ValidationLevel, str | None]:
        s, e = get_start_end(var)

        # use reference sequence of original variant, even if later converted (eg c_to_n)
        if (
            var.type in BASE_OFFSET_COORD_TYPES
            and var.posedit.pos is not None
            and isinstance(s, hgvs.location.BaseOffsetPosition)
            and isinstance(e, hgvs.location.BaseOffsetPosition)
            and (s.offset != 0 or e.offset != 0)
        ):
            return (
                ValidationLevel.WARNING,
                f"Cannot validate sequence of an intronic variant ({var!s})",
            )

        ref_checks = []
        if var.type == "p":
            if (
                not var.posedit
                or not var.posedit.pos
                or not var.posedit.pos.start
                or not var.posedit.pos.end
            ):
                return (ValidationLevel.VALID, None)
            ref_checks.append((
                var.ac,
                var.posedit.pos.start.pos,
                var.posedit.pos.start.pos,
                var.posedit.pos.start.aa,
            ))
            if var.posedit.pos.start.pos != var.posedit.pos.end.pos:
                ref_checks.append((
                    var.ac,
                    var.posedit.pos.end.pos,
                    var.posedit.pos.end.pos,
                    var.posedit.pos.end.aa,
                ))
        else:
            var_ref_seq = getattr(var.posedit.edit, "ref", None) or None
            var_n = self.vm.c_to_n(var) if var.type == "c" else var
            if var_n.posedit.pos.start.uncertain or var_n.posedit.pos.end.uncertain:
                ref_checks.append((var_n.ac, None, None, var_ref_seq))
            else:
                ref_checks.append((
                    var_n.ac,
                    var_n.posedit.pos.start.base,
                    var_n.posedit.pos.end.base,
                    var_ref_seq,
                ))

        for ac, var_ref_start, var_ref_end, var_ref_seq in ref_checks:
            if var_ref_start is None or var_ref_end is None or not var_ref_seq:
                continue

            # ref_seq is digit, as in "del6"
            try:
                int(var_ref_seq)
                continue
            except ValueError:
                pass

            if ac is None:
                msg = "Reference validation requires an accession"
                raise HGVSInvalidVariantError(msg)
            ref_seq = self.hdp.get_seq(ac, var_ref_start - 1, var_ref_end)
            if ref_seq != var_ref_seq:
                return (
                    ValidationLevel.ERROR,
                    str(var)
                    + ": "
                    + SEQ_ERROR_MSG.format(ref_seq=ref_seq, var_ref_seq=var_ref_seq),
                )

        return (ValidationLevel.VALID, None)

    def _c_within_cds_bound(self, var: SequenceVariant) -> tuple[ValidationLevel, str | None]:
        if var.type != "c":
            return (ValidationLevel.VALID, None)
        tx_info = self.hdp.get_tx_identity_info(var.require_ac())
        if tx_info.cds_start_i is None or tx_info.cds_end_i is None:
            msg = "The transcript lacks coding sequence boundaries"
            raise HGVSInvalidVariantError(msg)
        cds_length = tx_info.cds_end_i - tx_info.cds_start_i

        s, e = _nucleotide_positions(var)
        if not isinstance(s, hgvs.location.BaseOffsetPosition) or not isinstance(
            e, hgvs.location.BaseOffsetPosition
        ):
            msg = "Expected transcript positions with offsets"
            raise HGVSInvalidVariantError(msg)

        if s.datum == Datum.CDS_START and s.base and s.base > cds_length:
            return (
                ValidationLevel.ERROR,
                CDS_BOUND_ERROR_MSG.format(cds_length=cds_length),
            )
        if e.datum == Datum.CDS_START and e.base > cds_length:
            return (
                ValidationLevel.ERROR,
                CDS_BOUND_ERROR_MSG.format(cds_length=cds_length),
            )
        return (ValidationLevel.VALID, None)

    def _n_within_transcript_bounds(
        self, var: SequenceVariant
    ) -> tuple[ValidationLevel, str | None]:
        if var.type != "n":
            return (ValidationLevel.VALID, None)
        tx_info = self.hdp.get_tx_identity_info(var.require_ac())
        tx_len = sum(tx_info.lengths)

        s, e = _nucleotide_positions(var)
        if not isinstance(s, hgvs.location.BaseOffsetPosition) or not isinstance(
            e, hgvs.location.BaseOffsetPosition
        ):
            msg = "Expected transcript positions with offsets"
            raise HGVSInvalidVariantError(msg)

        if s.datum == Datum.SEQ_START and s.base and s.base <= 0:
            return (ValidationLevel.ERROR, TX_BOUND_ERROR_MSG.format())
        if e.datum == Datum.SEQ_START and e.base and e.base > tx_len:
            return (ValidationLevel.ERROR, TX_BOUND_ERROR_MSG.format())
        return (ValidationLevel.VALID, None)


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
