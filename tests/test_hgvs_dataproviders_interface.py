"""Tests for the version 4 data provider bridge"""

from unittest.mock import Mock

from hgvs.dataproviders.interface import Interface
from hgvs.dataproviders.models import GeneInfo, TranscriptInfo, TranscriptMappingOption


def test_bridge_converts_tx_info():
    v4 = Mock()
    v4.get_tx_info.return_value = {
        "tx_ac": "NM_000551.3",
        "alt_ac": "NC_000003.11",
        "alt_aln_method": "splign",
        "cds_start_i": 213,
        "cds_end_i": 855,
        "hgnc": "VHL",
    }
    hdp = Interface.from_v4(v4)
    assert hdp.get_tx_info("NM_000551.3", "NC_000003.11", "splign") == TranscriptInfo(
        tx_ac="NM_000551.3",
        alt_ac="NC_000003.11",
        alt_aln_method="splign",
        cds_start_i=213,
        cds_end_i=855,
        hgnc="VHL",
    )


def test_bridge_converts_gene_info():
    v4 = Mock()
    v4.get_gene_info.return_value = {
        "hgnc": "VHL",
        "maploc": "3p25.3",
        "descr": "von Hippel-Lindau tumor suppressor",
        "summary": None,
        "aliases": "HRCA1,RCA1,VHL1,pVHL",
    }
    hdp = Interface.from_v4(v4)
    assert hdp.get_gene_info("VHL") == GeneInfo(
        hgnc="VHL",
        maploc="3p25.3",
        descr="von Hippel-Lindau tumor suppressor",
        summary=None,
        aliases="HRCA1,RCA1,VHL1,pVHL",
    )


def test_bridge_converts_tx_mapping_options():
    v4 = Mock()
    v4.get_tx_mapping_options.return_value = [
        {"tx_ac": "NM_000551.3", "alt_ac": "NC_000003.11", "alt_aln_method": "splign"},
    ]
    hdp = Interface.from_v4(v4)
    assert hdp.get_tx_mapping_options("NM_000551.3") == [
        TranscriptMappingOption(
            tx_ac="NM_000551.3", alt_ac="NC_000003.11", alt_aln_method="splign"
        ),
    ]


def test_bridge_exposes_provider_attributes():
    assert Interface.from_v4(Mock(url="fake://v4")).url == "fake://v4"
