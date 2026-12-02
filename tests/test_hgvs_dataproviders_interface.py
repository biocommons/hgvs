"""Tests for the abstract data provider interface and the version 4 bridge"""

import pytest

from hgvs.dataproviders import models
from hgvs.dataproviders.interface import Interface

TX = "NM_000051.3"
TX_INFO = {
    "tx_ac": TX,
    "alt_ac": "AC_000143.1",
    "alt_aln_method": "splign",
    "cds_start_i": 385,
    "cds_end_i": 9556,
    "hgnc": "ATM",
}
TX_ARGS = (TX, "AC_000143.1", "splign")

# method: (arguments, version 4 result, model it becomes or None if delegated as-is)
V4 = {
    "get_tx_info": (TX_ARGS, TX_INFO, models.TranscriptInfo),
    "get_tx_for_gene": (("ATM",), [TX_INFO], models.TranscriptInfo),
    "get_tx_identity_info": (
        (TX,),
        {**TX_INFO, "alt_ac": TX, "alt_aln_method": "transcript", "lengths": [451, 97]},
        models.TranscriptIdentityInfo,
    ),
    "get_tx_mapping_options": (
        (TX,),
        [{"tx_ac": TX, "alt_ac": "NC_000011.9", "alt_aln_method": "splign"}],
        models.TranscriptMappingOption,
    ),
    "get_tx_for_region": (
        ("NC_000011.9", "splign", 108100000, 108100001),
        [
            {
                "tx_ac": TX,
                "alt_ac": "NC_000011.9",
                "alt_strand": 1,
                "alt_aln_method": "splign",
                "start_i": 108093558,
                "end_i": 108239829,
            }
        ],
        models.TranscriptRegionAlignment,
    ),
    "get_tx_exons": (
        TX_ARGS,
        [
            {
                "tx_ac": TX,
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
        ],
        models.TranscriptExon,
    ),
    "get_gene_info": (
        ("ATM",),
        {"hgnc": "ATM", "maploc": "11q22.3", "descr": None, "summary": None, "aliases": "AT1"},
        models.GeneInfo,
    ),
    "get_similar_transcripts": (
        (TX,),
        [
            {
                "tx_ac1": TX,
                "tx_ac2": "ENST00000278616",
                "hgnc_eq": True,
                "cds_eq": True,
                "es_fp_eq": False,
                "cds_es_fp_eq": True,
                "cds_exon_lengths_fp_eq": True,
            }
        ],
        models.TranscriptSimilarity,
    ),
    "data_version": ((), "fake", None),
    "schema_version": ((), "1.1", None),
    "get_acs_for_protein_seq": (("MAAA",), ["NP_000042.3"], None),
    "get_assembly_map": (("GRCh37",), {"NC_000011.9": "11"}, None),
    "get_pro_ac_for_tx_ac": ((TX,), "NP_000042.3", None),
    "get_seq": ((TX, 0, 3), "ATG", None),
}


def _v4_method(name):
    return lambda _self, *_args: V4[name][1]


# a version 4 provider: every interface method returns its V4 result
V4Provider = type(
    "V4Provider",
    (Interface,),
    {"required_version": "1.1", "url": "fake://v4", **{name: _v4_method(name) for name in V4}},
)


@pytest.mark.parametrize("method", sorted(V4))
def test_bridge_converts_v4_results(method):
    args, result, model = V4[method]
    if model is None:
        expected = result
    elif isinstance(result, list):
        expected = [model(**r) for r in result]
    else:
        expected = model(**result)
    assert getattr(Interface.from_v4(V4Provider()), method)(*args) == expected


def test_bridge_is_a_version_5_interface_exposing_provider_attributes():
    hdp = Interface.from_v4(V4Provider())
    assert hdp.interface_version() == 5
    assert hdp.url == "fake://v4"
    assert hdp.required_version == "1.1"
    with pytest.raises(AttributeError):
        _ = hdp.no_such_attribute


def test_bridge_passes_through_unknown_gene(monkeypatch):
    monkeypatch.setitem(V4, "get_gene_info", (("NOTAGENE",), None, models.GeneInfo))
    assert Interface.from_v4(V4Provider()).get_gene_info("NOTAGENE") is None


def test_bridge_rejects_dict_with_unknown_keys(monkeypatch):
    monkeypatch.setitem(
        V4, "get_tx_info", (TX_ARGS, {**TX_INFO, "bogus": 1}, models.TranscriptInfo)
    )
    with pytest.raises(TypeError, match="bogus"):
        Interface.from_v4(V4Provider()).get_tx_info(*TX_ARGS)
