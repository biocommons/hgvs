"""Utility class for creating an hgvsp SequenceVariant object,
given a transcript with variants applied.
Used in hgvsc to hgvsp conversion.

"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

import hgvs

from ..edit import AAExt, AAFs, AARefAlt, AASub, Dup
from ..exceptions import HGVSError
from ..location import AAPosition, Interval
from ..posedit import PosEdit

if TYPE_CHECKING:
    from hgvs.sequencevariant import SequenceVariant
    from hgvs.utils.altseqbuilder import AltTranscriptData
    from hgvs.utils.reftranscriptdata import RefTranscriptData

DBG = False


class AltSeqToHgvsp:
    def __init__(self, ref_data: RefTranscriptData, alt_data: AltTranscriptData) -> None:
        """Constructor

        :param ref_data: reference transcript record
        :type ref_data: recordtype
        :param alt_data: alt transcript record
        :type ref_data: recordtype
        """
        self._ref_data = ref_data
        self._alt_data = alt_data
        self._protein_accession = self._ref_data.protein_accession
        self._ref_seq = self._ref_data.aa_sequence
        self._alt_seq = self._alt_data.aa_sequence
        self._is_frameshift = self._alt_data.is_frameshift
        # An edit that shifts the reading frame is described as a frameshift (``fs``) whenever
        # the protein changes, even if the new stop lands at the reference stop position
        # (#1002). If the protein is unchanged, it is described as silent (#960).
        self._describe_as_fs = self._is_frameshift and self._alt_seq != self._ref_seq
        self._frameshift_start = self._alt_data.frameshift_start
        self._is_substitution = self._alt_data.is_substitution
        self._is_ambiguous = self._alt_data.is_ambiguous
        self._is_init_met = False

        if DBG:
            print(f"len ref seq:{len(self._ref_seq)} len alt seq:{len(self._alt_seq)}")
            print(f"fs start:{self._frameshift_start} protein ac:{self._protein_accession}")
            print(self._ref_seq)
            print(self._alt_seq)
            print(f"aa variant start: {self._alt_data.variant_start_aa}")
            print(self._ref_data.transcript_sequence)
            print(self._alt_data.transcript_sequence)

    def build_hgvsp(self) -> SequenceVariant:
        """Compare two amino acid sequences; generate an hgvs tag from the output

        :return list of variants in sequence order
        :rtype list of dict
        """

        start: int | str | None
        variants = []

        if not self._is_ambiguous and len(self._alt_seq) > 0:
            do_delins = True
            if self._ref_seq == self._alt_seq:
                # Silent p. variant
                start = self._alt_data.variant_start_aa
                if start is None:
                    msg = "Missing amino acid start position"
                    raise HGVSError(msg)
                if start - 1 < len(self._ref_seq):
                    deletion = self._ref_seq[start - 1]
                    insertion = deletion
                else:
                    start = ""
                    deletion = ""
                    insertion = ""
                variants.append({"start": start, "ins": insertion, "del": deletion})
                do_delins = False
            elif self._alt_seq[: self._alt_seq.find("*") + 1] == self._ref_seq:
                start = len(self._ref_seq)
                variants.append({"start": start, "ins": "*", "del": "*"})
                do_delins = False
            elif self._is_substitution and len(self._ref_seq) == len(self._alt_seq):
                diff_pos = [
                    (i, self._ref_seq[i], self._alt_seq[i])
                    for i in range(len(self._ref_seq))
                    if self._ref_seq[i] != self._alt_seq[i]
                ]
                if len(diff_pos) == 1:
                    (start, deletion, insertion) = diff_pos[0]
                    variants.append({"start": start + 1, "ins": insertion, "del": deletion})
                    do_delins = False

            if do_delins:
                if self._describe_as_fs:
                    if self._alt_data.variant_start_aa is None:
                        msg = "Missing amino acid start position"
                        raise HGVSError(msg)
                    start = self._alt_data.variant_start_aa - 1
                    while self._ref_seq[start] == self._alt_seq[start]:
                        start += 1
                    insertion = list(self._alt_seq[start:])
                    deletion = list(self._ref_seq[start:])
                    variants.append({"start": start + 1, "ins": insertion, "del": deletion})

                else:  # non-frameshifting delins or dup
                    # get size diff from diff in ref/alt lengths
                    if self._alt_data.variant_start_aa is None:
                        msg = "Missing amino acid start position"
                        raise HGVSError(msg)
                    start = self._alt_data.variant_start_aa - 1
                    delta = len(self._alt_seq) - len(self._ref_seq)
                    start_max = min(len(self._ref_seq), len(self._alt_seq))
                    while start < start_max and self._ref_seq[start] == self._alt_seq[start]:
                        start += 1
                    offset = start + abs(delta)

                    if start < len(self._ref_seq) - 1 and self._is_stop_lost():
                        # Residues before the stop codon change and translation reads
                        # through to a new stop. Describe everything from the first changed
                        # residue through both stops (e.g. Ser658_Ter659delinsLys...Ter),
                        # so that the description says the reference stop is lost. Aligning
                        # the new stop with the reference one would hide that (#941).
                        insertion = list(self._alt_seq[start:])
                        deletion = list(self._ref_seq[start:])
                        ref_sub = alt_sub = ""
                    elif delta > 0:  # net insertion
                        insertion = list(self._alt_seq[start:offset])
                        deletion = []
                        ref_sub = self._ref_seq[start:]
                        alt_sub = self._alt_seq[offset:]
                    elif delta < 0:  # net deletion
                        insertion = []
                        deletion = list(self._ref_seq[start:offset])
                        ref_sub = self._ref_seq[offset:]
                        alt_sub = self._alt_seq[start:]
                    else:
                        insertion = []
                        deletion = []
                        ref_sub = self._ref_seq[start:]
                        alt_sub = self._alt_seq[start:]

                    # from start, get del/ins out to last difference
                    diff_indices = [i for i in range(len(ref_sub)) if ref_sub[i] != alt_sub[i]]
                    if not diff_indices and not deletion and insertion[0] == "*":
                        diff_indices.append(0)
                    if diff_indices:
                        max_diff = diff_indices[-1] + 1
                        insertion.extend(list(alt_sub[:max_diff]))
                        deletion.extend(list(ref_sub[:max_diff]))

                    if "*" in insertion:
                        # translation halts at the inserted stop; drop anything past it
                        insertion = insertion[: insertion.index("*") + 1]

                    variants.append({"start": start + 1, "ins": insertion, "del": deletion})

            if DBG:
                print(variants)

        if self._is_ambiguous:
            var_ps = [
                self._create_variant(
                    None, None, "", "", acc=self._protein_accession, is_ambiguous=self._is_ambiguous
                )
            ]
        elif len(self._alt_seq) == 0:
            var_ps = [
                self._create_variant(
                    None,
                    None,
                    "",
                    "",
                    acc=self._protein_accession,
                    is_ambiguous=self._is_ambiguous,
                    is_no_protein=True,
                )
            ]
        else:
            var_ps = [
                self._convert_to_sequence_variants(x, self._protein_accession) for x in variants
            ]

        if len(var_ps) > 1:
            msg = "Got multiple AA variants - not supported"
            raise HGVSError(msg)
        return var_ps[0]

    #
    # internal methods
    #

    def _convert_to_sequence_variants(self, variant: dict[str, Any], acc: str) -> SequenceVariant:
        """Convert AA variant to an hgvs representation

        :param variant: contains start, del, and ins
        :type variant: dict
        :param acc: protein accession
        :type acc: str
        :return hgvs string
        :rtype str
        """
        ref: str | None
        alt: str | None
        start = variant["start"]
        insertion = "".join(variant["ins"])
        deletion = "".join(variant["del"])

        # defaults
        is_dup = False  # assume not dup
        fsext_len: int | str | None = None  # fs or ext length
        is_sub = False
        is_ext = False

        if start == 1:  # initial methionine is modified
            aa_start = aa_end = AAPosition(base=start, aa=deletion)
            ref = ""
            alt = ""
            self._is_init_met = True
            self._is_ambiguous = True  # side-effect

        if insertion and insertion.find("*") == 0:  # stop codon at variant position
            is_sub = True
            alt = "*"
            aa_start = aa_end = AAPosition(base=start, aa=deletion[0])
            ref = ""

        elif start == len(self._ref_seq):  # extension
            if not insertion:
                # the stop codon is lost but the transcript ends there (e.g. a stop codon
                # completed by the poly(A) tail), so the new C-terminus cannot be predicted
                return self._create_variant(None, None, "", "", acc=acc, is_ambiguous=True)
            # don't include the former stop codon
            fsext_len = len(insertion) - len(deletion) if self._alt_seq[-1] == "*" else "?"
            subst_at_stop_codon = insertion[0]

            aa_start = aa_end = AAPosition(base=start, aa="*")
            ref = ""
            alt = subst_at_stop_codon
            is_ext = True

        elif self._describe_as_fs:  # frameshift
            aa_start = aa_end = AAPosition(base=start, aa=deletion[0])
            ref = ""

            try:
                fsext_len = str(
                    insertion.index("*") + 1
                )  # start w/ 1st change; ends w/ * (inclusive)
            except ValueError:
                fsext_len = "?"

            alt = insertion[0]

        # no frameshift - sub/delins/dup
        elif insertion == deletion:  # silent
            aa_start = aa_end = AAPosition(base=start, aa=deletion)
            ref = alt = ""

        elif len(insertion) == len(deletion) == 1:  # substitution
            aa_start = aa_end = AAPosition(base=start, aa=deletion)
            ref = ""
            alt = insertion
            is_sub = True

        elif len(deletion) > 0:  # delins OR deletion OR stop codon at variant position
            ref = deletion
            end = start + len(deletion) - 1
            if len(insertion) > 0:  # delins
                aa_start = AAPosition(base=start, aa=deletion[0])
                aa_end = AAPosition(base=end, aa=deletion[-1]) if end > start else aa_start
                alt = insertion

            # deletion OR stop codon at variant position
            elif len(deletion) + start == len(self._ref_seq):  # stop codon at variant position
                aa_start = AAPosition(base=start, aa=deletion[0])
                aa_end = AAPosition(base=start, aa=deletion[0])
                ref = ""
                alt = "*"
                is_sub = True
            else:  # deletion
                aa_start = AAPosition(base=start, aa=deletion[0])
                aa_end = AAPosition(base=end, aa=deletion[-1]) if end > start else aa_start
                alt = None

        elif len(deletion) == 0:  # insertion OR duplication OR extension
            is_dup, dup_start = self._check_if_ins_is_dup(start, insertion)

            if is_dup:  # duplication
                if dup_start is None:
                    msg = "Missing amino acid start position"
                    raise HGVSError(msg)
                dup_end = dup_start + len(insertion) - 1
                aa_start = AAPosition(base=dup_start, aa=insertion[0])
                aa_end = AAPosition(base=dup_end, aa=insertion[-1])
                ref = alt = None

            else:  # insertion
                start -= 1
                end = start + 1

                aa_start = AAPosition(base=start, aa=self._ref_seq[start - 1])
                aa_end = AAPosition(base=end, aa=self._ref_seq[end - 1])
                ref = None
                alt = insertion

        else:  # should never get here
            msg = f"unexpected variant: {variant}"
            raise ValueError(msg)

        var_p = self._create_variant(
            aa_start,
            aa_end,
            ref,
            alt,
            fsext_len=fsext_len,
            is_dup=is_dup,
            acc=acc,
            is_ambiguous=self._is_ambiguous,
            is_sub=is_sub,
            is_ext=is_ext,
            is_init_met=self._is_init_met,
        )

        return var_p

    def _is_stop_lost(self) -> bool:
        """Whether an in-frame variant loses the reference stop codon and extends the protein

        True when translation of the alt transcript ends at a stop codon downstream of
        where the reference stop codon lies in the alt transcript, and the alt protein is
        longer than the reference protein. This is the protein consequence of a stop-loss
        variant; a variant that hits the stop codon but leaves a protein of the same or
        shorter length (e.g. one that rebuilds a stop in place) does not count.

        :return True if the reference stop is lost and the protein is extended
        :rtype bool
        """
        if not (self._ref_seq.endswith("*") and self._alt_seq.endswith("*")):
            return False
        if len(self._alt_seq) <= len(self._ref_seq):
            return False
        # 1-based transcript position of the last base of the stop codon that ends the
        # alt protein; cds_stop is where the reference stop codon ends in the alt transcript
        if self._alt_data.cds_start is None or self._alt_data.cds_stop is None:
            msg = "Cannot determine stop loss without coding sequence boundaries"
            raise HGVSError(msg)
        alt_stop_end = self._alt_data.cds_start - 1 + 3 * len(self._alt_seq)
        return alt_stop_end > self._alt_data.cds_stop

    def _check_if_ins_is_dup(self, start: int, insertion: str) -> tuple[bool, int | None]:
        """Helper to identify an insertion as a duplicate

        :param start: 1-based insertion start
        :type start: int
        :param insertion: sequence
        :type insertion: str
        :return (is duplicate, variant start)
        :rtype (bool, int)
        """
        is_dup = False  # assume no
        variant_start = None

        dup_candidate_start = start - len(insertion) - 1
        dup_candidate = self._ref_seq[dup_candidate_start : dup_candidate_start + len(insertion)]
        if insertion == dup_candidate:
            is_dup = True
            variant_start = dup_candidate_start + 1

        return is_dup, variant_start

    def _create_variant(
        self,
        start: AAPosition | None,
        end: AAPosition | None,
        ref: str | None,
        alt: str | None,
        *,
        fsext_len: int | str | None = None,
        is_dup: bool = False,
        acc: str | None = None,
        is_ambiguous: bool = False,
        is_sub: bool = False,
        is_ext: bool = False,
        is_no_protein: bool = False,
        is_init_met: bool = False,
    ) -> SequenceVariant:
        """Creates a SequenceVariant object"""

        posedit: AARefAlt | PosEdit | None
        edit: str | AARefAlt | AAExt | AAFs | Dup
        if is_init_met:
            posedit = AARefAlt(ref=ref, alt=alt, init_met=True)
        elif is_ambiguous:
            posedit = None
        else:
            interval = Interval(start=start, end=end)
            # Note - order matters
            if is_no_protein:
                edit = "0"
            elif is_sub:
                edit = AASub(ref=ref, alt=alt)
            elif is_ext:
                edit = AAExt(ref=ref, alt=alt, aaterm="*", length=fsext_len)
            elif self._describe_as_fs:
                edit = AAFs(ref=ref, alt=alt, length=fsext_len)
            elif is_dup:
                edit = Dup()
            elif ref == alt == "":
                edit = AARefAlt(ref="", alt="")
            else:
                edit = AARefAlt(ref=ref, alt=alt)
            posedit = PosEdit(
                pos=interval,
                edit=edit,
                uncertain=hgvs.global_config.mapping.inferred_p_is_uncertain,
            )
        var_p = hgvs.sequencevariant.SequenceVariant(acc, "p", posedit)
        return var_p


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
