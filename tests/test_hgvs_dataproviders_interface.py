"""Tests for the abstract data provider interface and the version 4 bridge"""

import pytest

from hgvs.dataproviders.interface import Interface
from hgvs.dataproviders.models import (
    GeneInfo,
    TranscriptExon,
    TranscriptIdentityInfo,
    TranscriptInfo,
    TranscriptMappingOption,
    TranscriptRegionAlignment,
    TranscriptSimilarity,
)

TX_INFO_DICT = {
    "hgnc": "ATM",
    "cds_start_i": 385,
    "cds_end_i": 9556,
    "tx_ac": "NM_000051.3",
    "alt_ac": "AC_000143.1",
    "alt_aln_method": "splign",
}
TX_INFO = TranscriptInfo(**TX_INFO_DICT)
TX_INFO_ARGS = ("NM_000051.3", "AC_000143.1", "splign")

TX_EXON_DICT = {
    "tx_ac": "NM_000051.3",
    "alt_ac": "AC_000143.1",
    "alt_aln_method": "splign",
    "alt_strand": 1,
    "ord": 0,
    "tx_start_i": 0,
    "tx_end_i": 451,
    "alt_start_i": 3972,
    "alt_end_i": 4423,
    "cigar": "451=",
}

TX_IDENTITY_INFO_DICT = {
    "tx_ac": "NM_199425.2",
    "alt_ac": "NM_199425.2",
    "alt_aln_method": "transcript",
    "cds_start_i": 283,
    "cds_end_i": 1003,
    "lengths": [707, 79, 410],
    "hgnc": "VSX1",
}


class V4Provider(Interface):
    """A provider written against interface version 4: get_tx_info returns a dict."""

    required_version = "1.1"
    url = "fake://v4"

    def __init__(self, tx_info_result):
        self._tx_info_result = tx_info_result
        self.calls = []
        super().__init__()

    def get_tx_info(self, tx_ac, alt_ac, alt_aln_method):
        self.calls.append(("get_tx_info", tx_ac, alt_ac, alt_aln_method))
        return self._tx_info_result

    def get_tx_identity_info(self, tx_ac):
        self.calls.append(("get_tx_identity_info", tx_ac))
        return dict(TX_IDENTITY_INFO_DICT)

    def get_tx_mapping_options(self, tx_ac):
        self.calls.append(("get_tx_mapping_options", tx_ac))
        return [
            {"tx_ac": tx_ac, "alt_ac": "NC_000011.9", "alt_aln_method": "splign"},
            {"tx_ac": tx_ac, "alt_ac": "NC_000011.9", "alt_aln_method": "blat"},
        ]

    def get_tx_for_region(self, alt_ac, alt_aln_method, start_i, end_i):
        self.calls.append(("get_tx_for_region", alt_ac, alt_aln_method, start_i, end_i))
        return [
            {
                "tx_ac": "NM_000051.3",
                "alt_ac": alt_ac,
                "alt_strand": 1,
                "alt_aln_method": alt_aln_method,
                "start_i": 108093558,
                "end_i": 108239829,
            }
        ]

    def get_tx_for_gene(self, gene):
        self.calls.append(("get_tx_for_gene", gene))
        return [dict(TX_INFO_DICT)]

    def get_gene_info(self, gene):
        self.calls.append(("get_gene_info", gene))
        if gene != "ATM":
            return None
        return {
            "hgnc": "ATM",
            "maploc": "11q22-q23",
            "descr": "ataxia telangiectasia mutated",
            "summary": None,
            "aliases": "AT1,ATA,ATC",
        }

    def get_similar_transcripts(self, tx_ac):
        self.calls.append(("get_similar_transcripts", tx_ac))
        return [
            {
                "tx_ac1": tx_ac,
                "tx_ac2": "ENST00000278616",
                "hgnc_eq": True,
                "cds_eq": True,
                "es_fp_eq": False,
                "cds_es_fp_eq": True,
                "cds_exon_lengths_fp_eq": True,
            }
        ]

    def data_version(self):
        return "fake"

    def schema_version(self):
        return "1.1"

    def get_tx_exons(self, tx_ac, alt_ac, alt_aln_method):
        self.calls.append(("get_tx_exons", tx_ac, alt_ac, alt_aln_method))
        return [dict(TX_EXON_DICT)]

    # the remaining abstract methods are not exercised here
    def get_acs_for_protein_seq(self, seq):
        raise NotImplementedError

    def get_assembly_map(self, assembly_name):
        raise NotImplementedError

    def get_pro_ac_for_tx_ac(self, tx_ac):
        self.calls.append(("get_pro_ac_for_tx_ac", tx_ac))
        return "NP_000042.3"

    def get_seq(self, ac, start_i=None, end_i=None):
        raise NotImplementedError


def test_bridge_is_a_version_5_interface():
    hdp = Interface.from_v4(V4Provider(dict(TX_INFO_DICT)))
    assert isinstance(hdp, Interface)
    assert hdp.interface_version() == 5


def test_bridge_converts_dict_tx_info_to_model():
    provider = V4Provider(dict(TX_INFO_DICT))
    hdp = Interface.from_v4(provider)
    assert hdp.get_tx_info(*TX_INFO_ARGS) == TX_INFO
    assert provider.calls == [("get_tx_info", *TX_INFO_ARGS)]


def test_bridge_converts_dict_tx_identity_info_to_model():
    provider = V4Provider(dict(TX_INFO_DICT))
    hdp = Interface.from_v4(provider)
    tx_identity_info = hdp.get_tx_identity_info("NM_199425.2")
    assert isinstance(tx_identity_info, TranscriptIdentityInfo)
    assert tx_identity_info.lengths == [707, 79, 410]
    assert tx_identity_info.hgnc == "VSX1"
    assert provider.calls == [("get_tx_identity_info", "NM_199425.2")]


def test_bridge_converts_dict_tx_mapping_options_to_models():
    provider = V4Provider(dict(TX_INFO_DICT))
    hdp = Interface.from_v4(provider)
    assert hdp.get_tx_mapping_options("NM_000051.3") == [
        TranscriptMappingOption("NM_000051.3", "NC_000011.9", "splign"),
        TranscriptMappingOption("NM_000051.3", "NC_000011.9", "blat"),
    ]
    assert provider.calls == [("get_tx_mapping_options", "NM_000051.3")]


def test_bridge_converts_dict_tx_for_region_to_models():
    provider = V4Provider(dict(TX_INFO_DICT))
    hdp = Interface.from_v4(provider)
    args = ("NC_000011.9", "splign", 108100000, 108100001)
    assert hdp.get_tx_for_region(*args) == [
        TranscriptRegionAlignment("NM_000051.3", "NC_000011.9", 1, "splign", 108093558, 108239829)
    ]
    assert provider.calls == [("get_tx_for_region", *args)]


def test_bridge_converts_dict_tx_exons_to_models():
    provider = V4Provider(dict(TX_INFO_DICT))
    hdp = Interface.from_v4(provider)
    assert hdp.get_tx_exons(*TX_INFO_ARGS) == [TranscriptExon(**TX_EXON_DICT)]
    assert provider.calls == [("get_tx_exons", *TX_INFO_ARGS)]


def test_bridge_converts_dict_tx_for_gene_to_models():
    provider = V4Provider(dict(TX_INFO_DICT))
    hdp = Interface.from_v4(provider)
    assert hdp.get_tx_for_gene("ATM") == [TX_INFO]
    assert provider.calls == [("get_tx_for_gene", "ATM")]


def test_bridge_converts_dict_gene_info_to_model():
    provider = V4Provider(dict(TX_INFO_DICT))
    hdp = Interface.from_v4(provider)
    assert hdp.get_gene_info("ATM") == GeneInfo(
        hgnc="ATM",
        maploc="11q22-q23",
        descr="ataxia telangiectasia mutated",
        summary=None,
        aliases="AT1,ATA,ATC",
    )
    assert provider.calls == [("get_gene_info", "ATM")]


def test_bridge_passes_through_unknown_gene():
    hdp = Interface.from_v4(V4Provider(dict(TX_INFO_DICT)))
    assert hdp.get_gene_info("NOTAGENE") is None


def test_bridge_converts_dict_similar_transcripts_to_models():
    provider = V4Provider(dict(TX_INFO_DICT))
    hdp = Interface.from_v4(provider)
    assert hdp.get_similar_transcripts("NM_000051.3") == [
        TranscriptSimilarity("NM_000051.3", "ENST00000278616", True, True, False, True, True)
    ]
    assert provider.calls == [("get_similar_transcripts", "NM_000051.3")]


def test_bridge_rejects_dict_with_unknown_keys():
    hdp = Interface.from_v4(V4Provider({**TX_INFO_DICT, "bogus": 1}))
    with pytest.raises(TypeError, match="bogus"):
        hdp.get_tx_info(*TX_INFO_ARGS)


def test_bridge_delegates_unchanged_methods_as_is():
    provider = V4Provider(dict(TX_INFO_DICT))
    hdp = Interface.from_v4(provider)
    assert hdp.get_pro_ac_for_tx_ac("NM_000051.3") == "NP_000042.3"
    assert provider.calls == [("get_pro_ac_for_tx_ac", "NM_000051.3")]
    assert hdp.schema_version() == "1.1"
    assert hdp.data_version() == "fake"


def test_bridge_exposes_provider_attributes():
    provider = V4Provider(dict(TX_INFO_DICT))
    hdp = Interface.from_v4(provider)
    assert hdp.url == "fake://v4"
    assert hdp.required_version == "1.1"
    with pytest.raises(AttributeError):
        _ = hdp.no_such_attribute
