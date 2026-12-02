"""Tests for the data provider models"""

import pickle

import pytest

from hgvs.dataproviders.models import (
    GeneInfo,
    TranscriptExon,
    TranscriptIdentityInfo,
    TranscriptInfo,
    TranscriptMappingOption,
    TranscriptRegionAlignment,
    TranscriptSimilarity,
)


@pytest.fixture
def tx_info():
    return TranscriptInfo(
        tx_ac="NM_000051.3",
        alt_ac="AC_000143.1",
        alt_aln_method="splign",
        cds_start_i=385,
        cds_end_i=9556,
        hgnc="ATM",
    )


def test_transcript_info_is_frozen(tx_info):
    with pytest.raises(AttributeError):
        tx_info.cds_start_i = 0


def test_transcript_info_round_trips_through_pickle(tx_info):
    assert pickle.loads(pickle.dumps(tx_info)) == tx_info  # noqa: S301 - trusted, built above


def test_transcript_info_has_no_dict_access(tx_info):
    with pytest.raises(TypeError):
        tx_info["cds_start_i"]


@pytest.fixture
def tx_identity_info():
    return TranscriptIdentityInfo(
        tx_ac="NM_199425.2",
        alt_ac="NM_199425.2",
        alt_aln_method="transcript",
        cds_start_i=283,
        cds_end_i=1003,
        lengths=[707, 79, 410],
        hgnc="VSX1",
    )


def test_transcript_identity_info_is_frozen(tx_identity_info):
    with pytest.raises(AttributeError):
        tx_identity_info.cds_start_i = 0


def test_transcript_identity_info_round_trips_through_pickle(tx_identity_info):
    restored = pickle.loads(pickle.dumps(tx_identity_info))  # noqa: S301 - trusted, built above
    assert restored == tx_identity_info


def test_transcript_mapping_option_compares_by_value():
    a = TranscriptMappingOption("NM_000551.3", "NC_000003.11", "splign")
    b = TranscriptMappingOption(tx_ac="NM_000551.3", alt_ac="NC_000003.11", alt_aln_method="splign")
    assert a == b
    assert len({a, b}) == 1
    with pytest.raises(AttributeError):
        a.alt_ac = "NC_000003.12"


def test_transcript_region_alignment_is_frozen_and_pickles():
    aln = TranscriptRegionAlignment(
        tx_ac="NM_000551.3",
        alt_ac="NC_000003.11",
        alt_strand=1,
        alt_aln_method="splign",
        start_i=10183318,
        end_i=10193744,
    )
    with pytest.raises(AttributeError):
        aln.start_i = 0
    assert pickle.loads(pickle.dumps(aln)) == aln  # noqa: S301 - trusted, built above


def test_transcript_exon_is_frozen_and_pickles():
    exon = TranscriptExon(
        tx_ac="NM_199425.2",
        alt_ac="NC_000020.10",
        alt_aln_method="splign",
        alt_strand=-1,
        ord=2,
        tx_start_i=786,
        tx_end_i=1196,
        alt_start_i=25059178,
        alt_end_i=25059588,
        cigar="410=",
    )
    with pytest.raises(AttributeError):
        exon.ord = 0
    assert pickle.loads(pickle.dumps(exon)) == exon  # noqa: S301 - trusted, built above


def test_gene_info_is_frozen_and_pickles():
    gene_info = GeneInfo(
        hgnc="VHL",
        maploc="3p25.3",
        descr="von Hippel-Lindau tumor suppressor",
        summary=None,
        aliases="HRCA1,RCA1",
    )
    with pytest.raises(AttributeError):
        gene_info.hgnc = "ATM"
    assert pickle.loads(pickle.dumps(gene_info)) == gene_info  # noqa: S301 - trusted, built above


def test_transcript_similarity_is_frozen_and_pickles():
    sim = TranscriptSimilarity(
        tx_ac1="NM_001285829.1",
        tx_ac2="ENST00000498907",
        hgnc_eq=True,
        cds_eq=False,
        es_fp_eq=True,
        cds_es_fp_eq=False,
        cds_exon_lengths_fp_eq=False,
    )
    with pytest.raises(AttributeError):
        sim.cds_eq = True
    assert pickle.loads(pickle.dumps(sim)) == sim  # noqa: S301 - trusted, built above
