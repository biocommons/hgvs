"""Tests for the version 4 data provider bridge"""

from dataclasses import fields
from unittest.mock import Mock

import pytest

from hgvs.dataproviders import models
from hgvs.dataproviders.interface import Interface


@pytest.mark.parametrize(
    ("method", "n_args", "model", "many"),
    [
        ("get_gene_info", 1, models.GeneInfo, False),
        ("get_similar_transcripts", 1, models.TranscriptSimilarity, True),
        ("get_tx_exons", 3, models.TranscriptExon, True),
        ("get_tx_for_gene", 1, models.TranscriptInfo, True),
        ("get_tx_for_region", 4, models.TranscriptRegionAlignment, True),
        ("get_tx_identity_info", 1, models.TranscriptIdentityInfo, False),
        ("get_tx_info", 3, models.TranscriptInfo, False),
        ("get_tx_mapping_options", 1, models.TranscriptMappingOption, True),
    ],
)
def test_bridge_converts_v4_dicts_to_models(method, n_args, model, many):
    row = {f.name: f.name for f in fields(model)}
    v4 = Mock(**{f"{method}.return_value": [row] if many else row})
    result = getattr(Interface.from_v4(v4), method)(*range(n_args))
    assert result == ([model(**row)] if many else model(**row))


def test_bridge_exposes_provider_attributes():
    assert Interface.from_v4(Mock(url="fake://v4")).url == "fake://v4"
