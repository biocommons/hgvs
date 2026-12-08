"""Data models returned by HGVS data providers.

These models are the contract between the hgvs library and any data
provider implementation.  A provider is responsible for mapping its own
storage schema onto these models; nothing in hgvs outside a provider
should depend on the provider's native representation.

All coordinates are interbase (0-based, half-open).  The ``_i`` suffix
marks an interbase coordinate.

"""

from dataclasses import dataclass


@dataclass(frozen=True, slots=True)
class GeneInfo:
    """Basic information about a gene.

    :param hgnc: HGNC gene symbol (e.g., ``ATM``)
    :param maploc: cytogenetic map location (e.g., ``11q22.3``), or
        ``None`` if not known
    :param descr: gene name (e.g., ``ATM serine/threonine kinase``), or
        ``None`` if not known
    :param summary: summary of the gene's function, or ``None`` if not known
    :param aliases: other symbols for the gene, comma-separated (e.g.,
        ``AT1,ATA,ATC``), or ``None`` if not known
    """

    hgnc: str
    maploc: str | None
    descr: str | None
    summary: str | None
    aliases: str | None


@dataclass(frozen=True, slots=True)
class TranscriptInfo:
    """A transcript as aligned to a reference sequence, with its CDS bounds.

    :param tx_ac: transcript accession with version (e.g., ``NM_000051.3``)
    :param alt_ac: accession of the reference sequence the transcript is
        aligned to (e.g., ``NC_000011.9``)
    :param alt_aln_method: alignment method (e.g., ``splign``, ``blat``)
    :param cds_start_i: CDS start on the transcript, or ``None`` for a
        non-coding transcript
    :param cds_end_i: CDS end on the transcript, or ``None`` for a
        non-coding transcript
    :param hgnc: HGNC gene symbol, or ``None`` if not known
    """

    tx_ac: str
    alt_ac: str
    alt_aln_method: str
    cds_start_i: int | None
    cds_end_i: int | None
    hgnc: str | None


@dataclass(frozen=True, slots=True)
class TranscriptIdentityInfo:
    """A transcript in its own coordinates, with its CDS bounds and exon lengths.

    :param tx_ac: transcript accession with version (e.g., ``NM_199425.2``)
    :param alt_ac: the transcript accession again: the transcript is its
        own reference sequence
    :param alt_aln_method: ``transcript``
    :param cds_start_i: CDS start on the transcript, or ``None`` for a
        non-coding transcript
    :param cds_end_i: CDS end on the transcript, or ``None`` for a
        non-coding transcript
    :param lengths: exon lengths in transcript order; their sum is the
        transcript length
    :param hgnc: HGNC gene symbol, or ``None`` if not known
    """

    tx_ac: str
    alt_ac: str
    alt_aln_method: str
    cds_start_i: int | None
    cds_end_i: int | None
    lengths: list[int]
    hgnc: str | None


@dataclass(frozen=True, slots=True)
class TranscriptMappingOption:
    """A reference sequence and alignment method that a transcript can be mapped with.

    :param tx_ac: transcript accession with version (e.g., ``NM_000051.3``)
    :param alt_ac: accession of the reference sequence the transcript is
        aligned to (e.g., ``NC_000011.9``)
    :param alt_aln_method: alignment method (e.g., ``splign``, ``blat``)
    """

    tx_ac: str
    alt_ac: str
    alt_aln_method: str


@dataclass(frozen=True, slots=True)
class TranscriptRegionAlignment:
    """The span of a transcript's alignment on a reference sequence.

    :param tx_ac: transcript accession with version (e.g., ``NM_000051.3``)
    :param alt_ac: accession of the reference sequence the transcript is
        aligned to (e.g., ``NC_000011.9``)
    :param alt_strand: strand of the alignment on the reference
        sequence, ``1`` or ``-1``
    :param alt_aln_method: alignment method (e.g., ``splign``, ``blat``)
    :param start_i: start of the aligned exons on the reference sequence
    :param end_i: end of the aligned exons on the reference sequence
    """

    tx_ac: str
    alt_ac: str
    alt_strand: int
    alt_aln_method: str
    start_i: int
    end_i: int


@dataclass(frozen=True, slots=True)
class TranscriptExon:
    """One exon of a transcript aligned to a reference sequence.

    :param tx_ac: transcript accession with version (e.g., ``NM_199425.2``)
    :param alt_ac: accession of the reference sequence the transcript is
        aligned to (e.g., ``NC_000020.10``)
    :param alt_aln_method: alignment method (e.g., ``splign``, ``blat``)
    :param alt_strand: strand of the alignment on the reference
        sequence, ``1`` or ``-1``
    :param ord: 0-based position of the exon in transcript order
    :param tx_start_i: exon start on the transcript
    :param tx_end_i: exon end on the transcript
    :param alt_start_i: exon start on the reference sequence
    :param alt_end_i: exon end on the reference sequence
    :param cigar: CIGAR string of the exon alignment, in reference
        sequence order, or ``None`` if the exon has no alignment
    """

    tx_ac: str
    alt_ac: str
    alt_aln_method: str
    alt_strand: int
    ord: int
    tx_start_i: int
    tx_end_i: int
    alt_start_i: int
    alt_end_i: int
    cigar: str | None


@dataclass(frozen=True, slots=True)
class TranscriptSimilarity:
    """How a transcript compares with another transcript.

    "es" is exon structure (exon start and end coordinates on a reference
    sequence) and "fp" is fingerprint.

    :param tx_ac1: the transcript compared from
    :param tx_ac2: the transcript compared to
    :param hgnc_eq: the transcripts have the same HGNC gene symbol
    :param cds_eq: the CDS sequences are identical
    :param es_fp_eq: the full exon structures, including UTRs, are identical
    :param cds_es_fp_eq: the CDS-clipped exon structures, excluding UTRs,
        are identical
    :param cds_exon_lengths_fp_eq: the CDS-clipped exon lengths are identical
    """

    tx_ac1: str
    tx_ac2: str
    hgnc_eq: bool | None
    cds_eq: bool | None
    es_fp_eq: bool | None
    cds_es_fp_eq: bool | None
    cds_exon_lengths_fp_eq: bool | None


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
