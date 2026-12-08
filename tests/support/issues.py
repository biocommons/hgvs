import os
import unittest

import hgvs.assemblymapper
import hgvs.dataproviders.uta
import hgvs.normalizer
import hgvs.parsers
import hgvs.validator
import hgvs.variantmapper
from support import CACHE


class IssuesTestCase(unittest.TestCase):
    """Shared fixtures for the tests/issues/test_0Nxx.py suites"""

    @classmethod
    def setUpClass(cls):
        cls.hdp = hgvs.dataproviders.uta.connect(
            mode=os.environ.get("HGVS_CACHE_MODE", "run"), cache=CACHE
        )
        cls.vm = hgvs.variantmapper.VariantMapper(cls.hdp, replace_reference=False)
        cls.vm_rr = hgvs.variantmapper.VariantMapper(cls.hdp, replace_reference=True)
        cls.hp = hgvs.parsers.Parser()
        cls.hn = hgvs.normalizer.Normalizer(cls.hdp)
        cls.hv = hgvs.validator.IntrinsicValidator()
        cls.am37 = hgvs.assemblymapper.AssemblyMapper(
            cls.hdp, replace_reference=True, assembly_name="GRCh37", alt_aln_method="splign"
        )
        cls.am38 = hgvs.assemblymapper.AssemblyMapper(
            cls.hdp, replace_reference=True, assembly_name="GRCh38", alt_aln_method="splign"
        )
        cls.vn = hgvs.normalizer.Normalizer(cls.hdp, shuffle_direction=3, cross_boundaries=True)
