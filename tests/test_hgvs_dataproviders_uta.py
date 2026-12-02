"""Tests uta postgresql client"""

import os
import re
import unittest
from unittest.mock import patch

import psycopg
import pytest

import hgvs.dataproviders.uta
import hgvs.edit
import hgvs.location
import hgvs.posedit
import hgvs.sequencevariant
import hgvs.variantmapper
from hgvs.dataproviders.models import (
    TranscriptExon,
    TranscriptMappingOption,
    TranscriptRegionAlignment,
    TranscriptSimilarity,
)
from hgvs.exceptions import HGVSDataNotAvailableError, HGVSError
from support import CACHE


class UTA_Base:
    def test_get_acs_for_protein_seq(self):
        exp = ["NP_001005405.1", "MD5_8fc09b1d9a38a8c55176a0fa922df227"]
        s = """
        mgccgcsggc gsgcggcgsg sggcgsgcgg cgssccvpic cckpvcccvp acscsscgsc
        ggskggcgsc gsskggcgsc gcsqsncckp ccsssgcgsf ccqsscskpc ccqssccqss
        cckpcccqss ccqsscfkpc ccqssccvpv ccqcki
        """

        s = re.sub(r"\s+", "", s.upper())
        assert sorted(self.hdp.get_acs_for_protein_seq(s)) == sorted(exp)

        exp = ["NP_071928.2", "MD5_ffb0d4adbd5e0b5d71678228b3696984"]
        s = """
        masetektha llqtcstesl isslglgafc lvadrllqfs tiqqndwlra lsdnavhcvi
        gmwswavvtg ikkktdfgei ilagflasvi dvdhfflags mslkaaltlp rrpflhcstv
        ipvvvltlkf tmhlfklkds wcflpwmlfi swtshhirdg irhglwicpf gktsplpfwl
        yviitsslph icsfvmyltg trqmmsskhg vridv
        """

        s = re.sub(r"\s+", "", s.upper())
        assert sorted(self.hdp.get_acs_for_protein_seq(s)) == sorted(exp)

    def test_get_gene_info(self):
        gene_info = self.hdp.get_gene_info("VHL")
        assert gene_info.hgnc == "VHL"
        assert gene_info.maploc == "3p25.3"
        assert gene_info.aliases == "HRCA1,RCA1,VHL1,pVHL"

    def test_get_tx_exons(self):
        tx_exons = self.hdp.get_tx_exons("NM_000551.3", "NC_000003.11", "splign")
        assert len(tx_exons) == 3
        assert all(isinstance(e, TranscriptExon) for e in tx_exons)
        assert [e.ord for e in tx_exons] == [0, 1, 2]
        assert tx_exons[0].tx_start_i == 0
        assert all(e.alt_strand == 1 for e in tx_exons)

    def test_get_tx_exons_invalid_tx_ac(self):
        with pytest.raises(HGVSDataNotAvailableError):
            self.hdp.get_tx_exons("NM_999999.9", "NC_000003.11", "splign")

    def test_get_tx_exons_invalid_alt_ac(self):
        with pytest.raises(HGVSDataNotAvailableError):
            self.hdp.get_tx_exons("NM_000551.3", "NC_000999.9", "splign")

    def test_get_tx_exons_invalid_alt_aln_method(self):
        with pytest.raises(HGVSDataNotAvailableError):
            self.hdp.get_tx_exons("NM_000551.3", "NC_000999.9", "best")

    def test_get_tx_for_gene(self):
        tig = self.hdp.get_tx_for_gene("VHL")

        expected_data = [
            ("NM_001354723.1", "NC_000003.11"),
            ("NM_198156.2", "NC_018914.2"),
            ("ENST00000345392", "NC_000003.11"),
        ]
        found = 0
        for row in tig:
            for t_tx_ac, t_alt_ac in expected_data:
                if t_tx_ac == row.tx_ac and t_alt_ac == row.alt_ac:
                    found += 1

        assert found == 3
        assert all(row.hgnc == "VHL" for row in tig)

    def test_get_tx_for_gene_invalid_gene(self):
        tig = self.hdp.get_tx_for_gene("GENE")
        assert len(tig) == 0

    def test_get_tx_info(self):
        tx_info = self.hdp.get_tx_info("NM_000051.3", "AC_000143.1", "splign")
        assert tx_info.cds_start_i == 385
        assert tx_info.cds_end_i == 9556
        assert tx_info.alt_ac == "AC_000143.1"

    def test_get_tx_info_invalid_tx_ac(self):
        with pytest.raises(HGVSDataNotAvailableError):
            self.hdp.get_tx_info("NM_999999.9", "AC_000143.1", "splign")

    def test_get_tx_identity_info(self):
        tx_identity_info = self.hdp.get_tx_identity_info("NM_000030.2")
        assert tx_identity_info.tx_ac == "NM_000030.2"
        assert tx_identity_info.alt_aln_method == "transcript"
        assert tx_identity_info.cds_start_i == 121
        assert tx_identity_info.cds_end_i == 1300
        assert tx_identity_info.lengths == [286, 193, 65, 101, 71, 85, 96, 70, 96, 129, 406]
        assert tx_identity_info.hgnc == "AGXT"

    def test_get_tx_mapping_options(self):
        tx_mapping_options = self.hdp.get_tx_mapping_options("NM_000551.3")
        assert (
            TranscriptMappingOption("NM_000551.3", "NC_000003.11", "splign") in tx_mapping_options
        )
        assert TranscriptMappingOption("NM_000551.3", "NC_000003.11", "blat") in tx_mapping_options

    def test_get_alignments_for_region_returns_models_filtered_by_method(self):
        rows = [
            {
                "tx_ac": "NM_000551.3",
                "alt_ac": "NC_000003.11",
                "alt_strand": 1,
                "alt_aln_method": method,
                "start_i": 10183318,
                "end_i": 10193744,
            }
            for method in ("splign", "blat")
        ]
        with patch.object(self.hdp, "_fetchall", return_value=rows):
            alignments = self.hdp.get_alignments_for_region(
                "NC_000003.11", 10183318, 10193744, alt_aln_method="splign"
            )
        assert alignments == [
            TranscriptRegionAlignment(
                "NM_000551.3", "NC_000003.11", 1, "splign", 10183318, 10193744
            )
        ]

    def test_get_similar_transcripts_returns_models(self):
        row = {
            "tx_ac1": "NM_001285829.1",
            "tx_ac2": "ENST00000498907",
            "hgnc_eq": True,
            "cds_eq": False,
            "es_fp_eq": True,
            "cds_es_fp_eq": False,
            "cds_exon_lengths_fp_eq": False,
        }
        # the test cache holds no get_similar_transcripts entries: bypass it
        with patch.object(self.hdp, "_fetchall", return_value=[row]):
            similar = self.hdp.get_similar_transcripts.__wrapped__("NM_001285829.1")
        assert similar == [TranscriptSimilarity(**row)]

    def test_get_tx_mapping_options_invalid(self):
        tx_info_options = self.hdp.get_tx_mapping_options("NM_999999.9")
        assert tx_info_options == []


class Test_hgvs_dataproviders_uta_UTA_default(unittest.TestCase, UTA_Base):
    @classmethod
    def setUpClass(cls):
        cls.hdp = hgvs.dataproviders.uta.connect(
            mode=os.environ.get("HGVS_CACHE_MODE", "run"), cache=CACHE
        )


class Test_hgvs_dataproviders_uta_UTA_default_with_pooling(unittest.TestCase, UTA_Base):
    @classmethod
    def setUpClass(cls):
        cls.hdp = hgvs.dataproviders.uta.connect(
            pooling=True, mode=os.environ.get("HGVS_CACHE_MODE", "run"), cache=CACHE
        )


@pytest.mark.network
class Test_hgvs_dataproviders_uta_with_pooling_without_cache(unittest.TestCase, UTA_Base):
    """
    Currently used to test pool errors, since we need to reach out to
    the database and not use the cache
    """

    @classmethod
    def setUpClass(cls):
        cls.hdp = hgvs.dataproviders.uta.connect(pooling=True)


class TestUTACache(Test_hgvs_dataproviders_uta_UTA_default):
    def _create_cdna_variant(self):
        start = hgvs.location.SimplePosition(118898437)
        end = hgvs.location.SimplePosition(118898437)
        iv = hgvs.location.Interval(start=start, end=end)
        edit = hgvs.edit.NARefAlt(ref="C", alt="T")
        posedit = hgvs.posedit.PosEdit(pos=iv, edit=edit)
        genomic_variant = hgvs.sequencevariant.SequenceVariant(
            ac="NC_000011.9",
            type="g",
            posedit=posedit,
        )
        variantmapper = hgvs.variantmapper.VariantMapper(self.hdp)
        return variantmapper.g_to_c(genomic_variant, "NM_001164277.1")

    def test_deterministic_cache_results(self):
        """
        Check that identical request to the UTA yields the same results.
        """
        var1 = self._create_cdna_variant()
        var2 = self._create_cdna_variant()
        assert str(var1) == str(var2)


class TestUTAPool(Test_hgvs_dataproviders_uta_with_pooling_without_cache):
    def test_use_putconn_on_lost_conn(self):
        """
        Check that it won't closeall instead of putconn for pooling
        when it loses the connection
        """

        def raise_operational_error(*_args, **_kwargs):
            raise psycopg.OperationalError

        with patch.object(self.hdp, "_pool") as mock_pool:
            mock_getconn = mock_pool.getconn.return_value
            mock_putconn = mock_pool.putconn
            mock_getconn.cursor.side_effect = raise_operational_error
            with pytest.raises(HGVSError):
                self.hdp.get_gene_info("PAH")
            mock_putconn.assert_called_with(mock_getconn)


if __name__ == "__main__":
    unittest.main()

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
