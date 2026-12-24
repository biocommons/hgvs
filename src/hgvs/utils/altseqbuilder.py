"""Utility to insert an hgvs variant into a transcript sequence.
Generates a record corresponding to the modified transcript sequence,
along with annotations for use in conversion to an hgvsp tag.
Used in hgvsc to hgvsp conversion.

"""

import logging
import math

from bioutils.sequences import TranslationTable, reverse_complement, translate_cds

from hgvs import global_config
from hgvs.exceptions import HGVSError

from ..edit import Dup, Inv, NARefAlt, Repeat
from ..enums import Datum

DBG = False

_logger = logging.getLogger(__name__)


class AltTranscriptData:
    def __init__(
        self,
        seq,
        cds_start,
        cds_stop,
        is_frameshift,
        variant_start_aa,
        accession,
        is_substitution=False,
        is_ambiguous=False,
        translation_table=TranslationTable.standard,
    ):
        """Create a variant sequence using inputs from VariantInserter
        :param seq: DNA sequence wiith variant incorporated
        :type seq: str or list
        :param cds_start: coding sequence start (1-based)
        :type cds_start: int
        :param cds_stop: coding sequence stop (1-based)
        :type cds_stop: int
        :param protein_accession: protein accession, e.g. NP_999999.2
        :type protein_accession: str
        :param is_frameshift: is this variant a frameshift
        :type is_frameshift: bool
        :param variant_start_aa: AA start index (1-based) for this variant
        :type variant_start_aa: int
        :param is_substitution: flag if this is a substitution AA variant
        :type is_substitution: bool
        :param is_ambiguous: flag if variant is "?"
        :type is_ambiguous: bool
        :return variant sequence data
        :rtype attrs
        """

        if len(seq) > 0:
            if isinstance(seq, str):
                seq = list(seq)
            seq_cds = seq[cds_start - 1 :]
            seq_cds = "".join(seq_cds)
            seq_aa = translate_cds(
                seq_cds, full_codons=False, ter_symbol="X", translation_table=translation_table
            )
            stop_pos = seq_aa[: (cds_stop - cds_start + 1) // 3].rfind("*")
            if stop_pos == -1:
                stop_pos = seq_aa.find("*")
            if stop_pos != -1:
                seq_aa = seq_aa[: stop_pos + 1]
        else:
            seq_aa = []

        self.transcript_sequence = "".join(seq)
        self.aa_sequence = seq_aa
        self.cds_start = cds_start
        self.cds_stop = cds_stop
        self.protein_accession = accession
        self.is_frameshift = is_frameshift
        self.variant_start_aa = variant_start_aa
        self.frameshift_start = None
        self.is_substitution = is_substitution
        self.is_ambiguous = is_ambiguous


class AltSeqBuilder:
    EXON = "exon"
    INTRON = "intron"
    F_UTR = "five utr"
    T_UTR = "three utr"
    WHOLE_GENE = "whole gene"

    def __init__(self, var_c, transcript_data, translation_table=TranslationTable.standard):
        """Constructor

        :param var_c: representation of hgvs variant
        :type var_c: SequenceVariant
        :param transcript_data: representation of transcript
        :type transcript_data: attrs

        """
        self._var_c = var_c
        self._transcript_data = transcript_data
        if DBG:
            print(transcript_data.transcript_sequence)

        # check reference for special characteristics
        self._ref_has_multiple_stops = self._transcript_data.aa_sequence.count("*") > 1
        self._translation_table = translation_table

    def build_altseq(self):
        """given a variant and a sequence, incorporate the variant and return the new sequence

        Data structure returned is analogous to the data structure used to return the variant sequence,
        but with an additional parameter denoting the start of a frameshift that should affect all bases
        downstream.

        :returns variant sequence data
        :rtype list of dictionaries
        """
        not_cds = "not_cds_variant"
        whole_gene_deleted = "whole_gene_deleted"

        type_map = {
            NARefAlt: self._incorporate_delins,
            Dup: self._incorporate_dup,
            Inv: self._incorporate_inv,
            Repeat: self._incorporate_repeat,
            not_cds: self._create_alt_equals_ref_noncds,
            whole_gene_deleted: self._create_no_protein,
        }

        # should loop over each allele rather than assume only 1 variant; return a list for now
        alt_data = []

        variant_location = self.get_variant_region()

        if variant_location == self.EXON:
            edit_type = type(self._var_c.posedit.edit)
        elif variant_location in {self.INTRON, self.T_UTR}:
            edit_type = not_cds
        elif variant_location == self.F_UTR:
            # TODO: handle case where variant introduces a Met (new start)
            edit_type = not_cds
        elif variant_location == self.WHOLE_GENE:
            if self._var_c.posedit.edit.type == "del":
                edit_type = whole_gene_deleted
            elif self._var_c.posedit.edit.type == "dup":
                _logger.warning(
                    "Whole-gene duplication; consequence assumed to not affect protein product"
                )
                edit_type = not_cds
            elif self._var_c.posedit.edit.type == "inv":
                _logger.warning(
                    "Whole-gene inversion; consequence assumed to not affect protein product"
                )
                edit_type = not_cds
            else:
                edit_type = not_cds
        else:  # should never get here
            msg = f"value_location = {variant_location}"
            raise ValueError(msg)

        try:
            this_alt_data = type_map[edit_type]()
        except KeyError as err:
            msg = f"c to p translation unsupported for {self._var_c} type {edit_type}"
            raise NotImplementedError(msg) from err

        # get the start of the "terminal" frameshift (i.e. one never "cancelled out")
        this_alt_data = self._get_frameshift_start(this_alt_data)
        alt_data.append(this_alt_data)
        if DBG:
            print(this_alt_data.transcript_sequence)

        return alt_data

    @property
    def _boundary_region(self):
        """Region classification for variants sitting exactly at an exon/intron boundary."""
        return self.INTRON if global_config.mapping.ins_at_boundary_is_intronic else self.EXON

    def _is_at_boundary(self):
        """Return True if this ins/dup variant lies at an exon/intron boundary."""
        edit_type = self._var_c.posedit.edit.type
        pos = self._var_c.posedit.pos
        if edit_type == "dup":
            return (
                (
                    pos.start.base in self._transcript_data.exon_start_positions
                    and pos.start.offset == 0
                )
                or (
                    pos.end.base in self._transcript_data.exon_end_positions and pos.end.offset == 0
                )
                or pos.end.offset == -1
                or pos.start.offset == 1
            )
        if edit_type == "ins":
            return (pos.start.offset == -1 and pos.end.offset == 0) or (
                pos.start.offset == 0 and pos.end.offset == 1
            )
        return False

    def get_variant_region(self):
        """Categorize variant by location in transcript (5'utr, exon, intron, 3'utr)

        An ``ins`` or ``dup`` is a 3'UTR variant as soon as its end position lies
        in the 3'UTR (e.g. ``c.N_*1ins``, ``c.N_*1dup``, ``c.*1dup``): the new
        bases land after the stop codon and the coding sequence is untouched
        (#715, #931). An ``ins``/``dup`` whose interval ends on the last base of
        the stop codon (``c.Ndup``, ``c.N-1_Nins``) is not a UTR variant: we still
        want a protein description for variants touching the stop codon, so it is
        reported as stop-retained (#895).

        :return "exon", "intron", "five_utr", "three_utr", "whole_gene"
        :rtype str
        """
        pos = self._var_c.posedit.pos

        if pos.end.datum == Datum.CDS_END and (
            pos.start.datum == Datum.CDS_END or self._var_c.posedit.edit.type in ("dup", "ins")
        ):
            return self.T_UTR
        if pos.start.base < 0 and pos.end.base < 0:
            return self.F_UTR
        if pos.start.base < 0 and pos.end.datum == Datum.CDS_END:
            return self.WHOLE_GENE
        if self._is_at_boundary():
            return self._boundary_region
        if pos.start.offset != 0 or pos.end.offset != 0:
            return self.INTRON
        return self.EXON

    # def _is_intron_only(self):
    #     """Checks if variant is entirely intronic"""
    #
    #     # case 1: same base,same sign on offset -> start, end are anchored from the same base
    #     same_start = self._var_c.posedit.pos.start.base == self._var_c.posedit.pos.end.base
    #     pos_offset = self._var_c.posedit.pos.start.offset > 0 and self._var_c.posedit.pos.end.offset > 0
    #     neg_offset = self._var_c.posedit.pos.start.offset < 0 and self._var_c.posedit.pos.end.offset < 0
    #
    #     # case 2: start, end between 2 different exon bases but don't overlap either
    #     same_start_plus_1 = (self._var_c.posedit.pos.start.base + 1) == self._var_c.posedit.pos.end.base
    #     pm_offset = self._var_c.posedit.pos.start.offset > 0 and self._var_c.posedit.pos.end.offset < 0
    #
    #     # other types of introns would overlap at least 1 exon base
    #
    #     return (same_start and (pos_offset or neg_offset)) or (same_start_plus_1 and pm_offset)

    def _incorporate_delins(self):
        """Incorporate delins"""
        seq, cds_start, cds_stop, start, end = self._setup_incorporate()

        ref = self._var_c.posedit.edit.ref
        alt = self._var_c.posedit.edit.alt
        ref_length = (
            end - start if ref is not None else 0
        )  # can't just get from ref since ref isn't always known
        alt_length = (
            len(self._var_c.posedit.edit.alt) if self._var_c.posedit.edit.alt is not None else 0
        )
        net_base_change = alt_length - ref_length
        # A delins may spell out reference bases that it does not change. Without them, an
        # interval that reaches the 3'UTR may turn out to end before it (#1006).
        edit_stays_in_cds = (
            ref is not None
            and alt is not None
            and start + self._trimmed_end(seq[start:end], alt) <= cds_stop
        )
        cds_stop += net_base_change

        # incorporate the variant into the sequence (depending on the type)
        is_substitution = False
        if ref is not None and alt is not None:  # delins or SNP
            seq[start:end] = list(alt)
            if len(ref) == 1 and len(alt) == 1:
                is_substitution = True
        elif ref is not None:  # deletion
            del seq[start:end]
        else:  # insertion
            seq[start + 1 : start + 1] = list(alt)  # insertion in list before python list index

        if DBG:
            print(f"net base change: {net_base_change}")
        is_frameshift = net_base_change % 3 != 0
        if (
            self._var_c.posedit.pos.start.datum == Datum.CDS_START
            and self._var_c.posedit.pos.end.datum == Datum.CDS_END
            and not edit_stays_in_cds
        ):
            is_frameshift = True
        if alt and ref is None:
            insert_seq_idx = start + 1
            if insert_seq_idx >= cds_start - 1:
                replacement = self._stop_truncated_insert(seq, cds_start, insert_seq_idx, len(alt))
                if replacement is not None:
                    is_frameshift = False
                    seq[insert_seq_idx : insert_seq_idx + len(alt)] = replacement
                    cds_stop += len(replacement) - len(alt)
        # use max of mod 3 value and 1 (in event that indel starts in the 5'utr range)
        variant_start_aa = max(math.ceil(self._var_c.posedit.pos.start.base / 3.0), 1)

        alt_data = AltTranscriptData(
            seq,
            cds_start,
            cds_stop,
            is_frameshift,
            variant_start_aa,
            self._transcript_data.protein_accession,
            is_substitution=is_substitution,
            is_ambiguous=self._ref_has_multiple_stops,
            translation_table=self._translation_table,
        )
        return alt_data

    def _incorporate_dup(self):
        """Incorporate dup into sequence"""
        seq, cds_start, cds_stop, _start, end = self._setup_incorporate()

        if not self._var_c.posedit.edit.ref:
            msg = "Duplication variant is missing reference sequence"
            raise HGVSError(msg)

        dup_seq = self._var_c.posedit.edit.ref
        seq[end:end] = dup_seq
        cds_stop += len(dup_seq)

        is_frameshift = len(dup_seq) % 3 != 0
        if end >= cds_start - 1:
            replacement = self._stop_truncated_insert(seq, cds_start, end, len(dup_seq))
            if replacement is not None:
                is_frameshift = False
                seq[end : end + len(dup_seq)] = replacement
                cds_stop += len(replacement) - len(dup_seq)
        # a dup ending on the last base of the stop codon is attributed to the stop codon,
        # matching the equivalent insertion, rather than to a residue past the C-terminus
        n_codons = (self._transcript_data.cds_stop - self._transcript_data.cds_start + 1) // 3
        variant_start_aa = min(math.ceil((self._var_c.posedit.pos.end.base + 1) / 3.0), n_codons)

        alt_data = AltTranscriptData(
            seq,
            cds_start,
            cds_stop,
            is_frameshift,
            variant_start_aa,
            self._transcript_data.protein_accession,
            is_ambiguous=self._ref_has_multiple_stops,
            translation_table=self._translation_table,
        )
        return alt_data

    def _incorporate_inv(self):
        """Incorporate inv into sequence"""
        seq, cds_start, cds_stop, start, end = self._setup_incorporate()

        seq[start:end] = list(reverse_complement("".join(seq[start:end])))

        is_frameshift = False
        variant_start_aa = max(math.ceil(self._var_c.posedit.pos.start.base / 3.0), 1)

        alt_data = AltTranscriptData(
            seq,
            cds_start,
            cds_stop,
            is_frameshift,
            variant_start_aa,
            self._transcript_data.protein_accession,
            is_ambiguous=self._ref_has_multiple_stops,
            translation_table=self._translation_table,
        )
        return alt_data

    def _incorporate_repeat(self):
        """Incorporate repeat int sequence"""
        msg = f"hgvs c to p conversion does not support {self._var_c} type: repeats"
        raise NotImplementedError(msg)

    @staticmethod
    def _trimmed_end(ref, alt) -> int:
        """Index in ref just past the last base that replacing ref with alt changes.

        The bases shared at the start are set aside first, so that an edit that can
        be placed at several positions gets the most 3' one, as in HGVS."""
        start = 0
        while start < min(len(ref), len(alt)) and ref[start] == alt[start]:
            start += 1
        end, alt_end = len(ref), len(alt)
        while min(end, alt_end) > start and ref[end - 1] == alt[alt_end - 1]:
            end -= 1
            alt_end -= 1
        return end

    def _stop_truncated_insert(
        self, seq, cds_start, insert_seq_idx, insert_len
    ) -> list[str] | None:
        """If the insert_len bases inserted into seq at insert_seq_idx contain a
        stop codon in the CDS reading frame, return the bases that should
        replace them, else None.

        Translation halts at the inserted stop, so the bases after it are never
        read. The replacement is the bases from insert_seq_idx through the stop
        (including any reference bases that completed it), followed by the
        frame_offset reference bases immediately preceding the insertion point.
        This keeps the downstream reference in frame and rebuilds the split
        codon unchanged right after the stop, so the protein description depends
        only on the bases that are actually translated. Without it, leftover
        inserted bases would combine with reference bases into an arbitrary
        codon and decide between an ins and a delins description."""
        stop_end = self._find_insert_stop(seq, cds_start, insert_seq_idx, insert_len)
        if stop_end is None:
            return None
        frame_offset = self._frame_offset(cds_start, insert_seq_idx)
        return seq[insert_seq_idx:stop_end] + seq[insert_seq_idx - frame_offset : insert_seq_idx]

    def _find_insert_stop(self, seq, cds_start, insert_seq_idx, insert_len) -> int | None:
        """If translating the insert_len bases inserted into seq at
        insert_seq_idx in the CDS reading frame yields a stop codon, return the
        sequence index just past that stop, else None.

        A partial codon at the end of the insertion is completed with the
        reference bases that follow it in seq so a stop that straddles the end
        of the insertion is found. In that case the returned index is past the
        end of the inserted bases."""
        frame_offset = self._frame_offset(cds_start, insert_seq_idx)
        insert_end = insert_seq_idx + insert_len
        end_frame_offset = self._frame_offset(cds_start, insert_end)
        end_padding_len = 3 - end_frame_offset if end_frame_offset else 0
        framed = ("N" * frame_offset) + "".join(seq[insert_seq_idx : insert_end + end_padding_len])
        ins_aa = translate_cds(
            framed, full_codons=False, ter_symbol="X", translation_table=self._translation_table
        )
        stop_aa_idx = ins_aa.find("*")
        if stop_aa_idx == -1:
            return None
        return insert_seq_idx + (stop_aa_idx + 1) * 3 - frame_offset

    def _frame_offset(self, cds_start, seq_idx) -> int:
        """Position of seq_idx within its codon in the CDS reading frame (0 to 2)."""
        return (seq_idx - (cds_start - 1)) % 3

    def _setup_incorporate(self):
        """Helper to setup incorporate functions
        :return (transcript sequence, cds start [1-based], cds stop [1-based],
        cds start index in seq [inc, 0-based], cds end index in seq [excl, 0-based])
        :rtype (list, int, int, int, int)
        """
        seq = list(self._transcript_data.transcript_sequence)

        # get initial start/end points; will modify these based on the variant length
        cds_start = self._transcript_data.cds_start
        cds_stop = self._transcript_data.cds_stop

        start_end = []
        for pos in (self._var_c.posedit.pos.start, self._var_c.posedit.pos.end):
            # list is zero-based; seq pos is 1-based
            if pos.datum == Datum.CDS_START:
                if pos.base < 0:  # 5' UTR; no base 0, so c.-1 is index cds_start - 2
                    result = (cds_start - 1) + pos.base
                elif pos.offset < 0:  # cds/intron
                    result = (cds_start - 1) + pos.base - 2
                else:
                    result = (cds_start - 1) + pos.base - 1
            elif pos.datum == Datum.CDS_END:  # 3' UTR
                result = cds_stop + pos.base - 1
            else:
                msg = "Unsupported/unexpected location"
                raise NotImplementedError(msg)
            start_end.append(result)

        # unpack; increment end by 1 (0-based exclusive)
        (start, end) = start_end
        end += 1

        if DBG:
            print(
                f"len seq:{len(seq)} cds_start:{cds_start} cds_stop:{cds_stop} start:{start} end:{end}"
            )
        return seq, cds_start, cds_stop, start, end

    def _create_alt_equals_ref_noncds(self):
        """Create an alt seq that matches the reference (for non-cds variants)"""
        alt_data = AltTranscriptData(
            list(self._transcript_data.transcript_sequence),
            self._transcript_data.cds_start,
            self._transcript_data.cds_stop,
            False,
            None,
            self._transcript_data.protein_accession,
            is_ambiguous=True,
            translation_table=self._translation_table,
        )
        return alt_data

    def _create_no_protein(self):
        """Create a no-protein result"""
        alt_data = AltTranscriptData(
            [],
            None,
            None,
            False,
            None,
            self._transcript_data.protein_accession,
            is_ambiguous=False,
            translation_table=self._translation_table,
        )
        return alt_data

    def _get_frameshift_start(self, variant_data):
        """Get starting position (AA ref index) of the last frameshift
        which affects the rest of the sequence, i.e. not offset by subsequent frameshifts
        :param variant_data: info on each variant
        :type variant_data: attrs
        :return variant data with additional field for AA index (1-based) of the frameshift start
        :rtype attrs
        """

        if DBG:
            print(f"is_frameshift:{variant_data.is_frameshift}")
            print(f"variant_start_aa:{variant_data.variant_start_aa}")
        if variant_data.is_frameshift:
            variant_data.frameshift_start = variant_data.variant_start_aa
        return variant_data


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
