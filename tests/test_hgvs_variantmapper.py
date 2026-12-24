import unittest

import pytest

import hgvs.exceptions
from hgvs.exceptions import HGVSError, HGVSInvalidVariantError


@pytest.mark.vcr
def test_add_gene_symbol(am38, parser):
    ags = am38.add_gene_symbol
    var_g = parser.parse("NC_000007.13:g.21940852_21940908del")

    am38.add_gene_symbol = True
    var_t = am38.g_to_t(var_g, "NM_003777.3")
    assert str(var_t) == "NM_003777.3(DNAH11):c.13552_*36del"

    am38.add_gene_symbol = False
    var_t = am38.g_to_t(var_g, "NM_003777.3")
    assert str(var_t) == "NM_003777.3:c.13552_*36del"

    am38.add_gene_symbol = ags


@pytest.mark.usefixtures("variant_mapper_setup")
@pytest.mark.quick
class Test_VariantMapper_Exceptions(unittest.TestCase):
    def test_map_stop_retained(self):
        hgvs_c = "NM_001253909.2:c.416_417insGTG"
        var_c = self.hp.parse_hgvs_variant(hgvs_c)
        var_p = self.vm.c_to_p(var_c)

        assert str(var_p) == "NP_001240838.1:p.(Ter139Ter)"

    def test_c_to_p_unchanged_protein_is_not_frameshift(self):
        """Indels whose length is not a multiple of 3 but that rebuild the
        displaced codons and the stop codon in place leave the protein
        unchanged, so they must not be described as frameshifts (#960)."""
        cases = [
            # insertion re-creating the last codons and the stop from downstream reference bases
            ("NM_000206.3:c.1098_1099insCCTGAAA", "NP_000197.1:p.(Lys366=)"),
            # deletion across the stop codon; the 3'UTR supplies an identical tail and stop
            ("NM_005356.5:c.1524_*3del", "NP_005347.3:p.(Gln508=)"),
            # delins changing the last sense codon synonymously and restoring the stop
            ("NM_206933.4:c.15606_15608delinsTT", "NP_996816.3:p.(Leu5202=)"),
        ]
        for hgvs_c, expected in cases:
            with self.subTest(hgvs_c=hgvs_c):
                var_p = self.vm.c_to_p(self.hp.parse_hgvs_variant(hgvs_c))
                assert str(var_p) == expected

    def test_c_to_p_frameshift_with_stop_in_place_is_fs(self):
        """A frame-shifting edit that changes the protein is described as ``fs`` even
        when the new stop lands at the reference stop position (#1002)."""
        cases = [
            ("NM_206933.4:c.15604_15608delinsTTTT", "NP_996816.3:p.(Leu5202PhefsTer2)"),
            ("NM_000206.3:c.1098_1099insCGTGAAA", "NP_000197.1:p.(Pro367ArgfsTer4)"),
            ("NM_000206.3:c.1094_1100dup", "NP_000197.1:p.(Glu368LysfsTer3)"),
            ("NM_005356.5:c.1526_*1delinsACTG", "NP_005347.3:p.(Pro509HisfsTer2)"),
            # ClinVar variants with a long shifted stretch ending at the reference stop
            ("NM_000089.3:c.4001_4004delATAA", "NP_000080.2:p.(Asn1334SerfsTer34)"),
            ("NM_005208.4:c.585_588delGAGA", "NP_005199.2:p.(Arg196SerfsTer21)"),
            # control: the stop moves
            ("NM_206933.4:c.15604del", "NP_996816.3:p.(Leu5202CysfsTer31)"),
        ]
        for hgvs_c, expected in cases:
            with self.subTest(hgvs_c=hgvs_c):
                var_p = self.vm.c_to_p(self.hp.parse_hgvs_variant(hgvs_c))
                assert str(var_p) == expected

    def test_c_to_p_delins_spelled_across_stop(self):
        """A delins that reaches the 3'UTR only by spelling out unchanged bases is
        described like the shorter variant inside the CDS (#1006)."""
        cases = [
            # c.1526C>A
            ("NM_005356.5:c.1526_*1delinsATTGAG", "NP_005347.3:p.(Pro509His)"),
            # c.1526delinsTTATGCA
            ("NM_005356.5:c.1526_*1delinsTTATGCATTGAG", "NP_005347.3:p.(Pro509delinsLeuMetHis)"),
            # controls: the frame shifts, or the stop codon is removed
            ("NM_005356.5:c.1526_*1delinsACTTGAG", "NP_005347.3:p.(Pro509HisfsTer18)"),
            ("NM_005356.5:c.1526_*1delinsATT", "NP_005347.3:p.(Pro509HisfsTer2)"),
        ]
        for hgvs_c, expected in cases:
            with self.subTest(hgvs_c=hgvs_c):
                var_p = self.vm.c_to_p(self.hp.parse_hgvs_variant(hgvs_c))
                assert str(var_p) == expected

    def test_gcrp_invalid_input_type(self):
        hgvs_g = "NC_000007.13:g.36561662C>T"
        hgvs_c = "NM_001637.3:c.1582G>A"

        var_g = self.hp.parse_hgvs_variant(hgvs_g)
        var_c = self.hp.parse_hgvs_variant(hgvs_c)

        cases = {
            "gc": (self.vm.g_to_c, (var_c, "NM_001637.3")),
            "gr": (self.vm.g_to_n, (var_c, "NM_001637.3")),
            "gt": (self.vm.g_to_t, (var_c, "NM_001637.3")),
            "rg": (self.vm.n_to_g, (var_c, "NM_001637.3")),
            "cg": (self.vm.c_to_g, (var_g, "NM_001637.3")),
            "tg": (self.vm.t_to_g, (var_g, "NM_001637.3")),
            "cr": (self.vm.c_to_n, (var_g,)),
            "rc": (self.vm.n_to_c, (var_g,)),
            "cp": (self.vm.c_to_p, (var_g, None)),
        }

        failures = []
        for key, (func, args) in cases.items():
            try:
                func(*args)
                failures.append(key)
            except hgvs.exceptions.HGVSInvalidVariantError:
                pass

        self.assertFalse(failures, f"conversions not failing: {failures}")

    def test_gc_invalid_input_nm_accession(self):
        hgvs_g = "NC_000007.13:g.36561662C>T"
        var_g = self.hp.parse_hgvs_variant(hgvs_g)
        with self.assertRaises(hgvs.exceptions.HGVSError):
            self.vm.c_to_p(var_g, "NM_999999.1")

    def test_undefined_cds(self):
        """Raise exception when requesting mapping to/from c. with non-coding transcript"""
        hgvs_n = "NR_111984.1:n.44G>A"  # legit
        hgvs_c = "NR_111984.1:c.44G>A"  # bogus: c. with non-coding tx accession
        var_n = self.hp.parse_hgvs_variant(hgvs_n)
        var_c = self.hp.parse_hgvs_variant(hgvs_c)

        with self.assertRaises(hgvs.exceptions.HGVSUsageError):
            var_c = self.vm.n_to_c(var_n)  # n_to_c: transcript is non-coding

        with self.assertRaises(hgvs.exceptions.HGVSUsageError):
            var_c = self.vm.c_to_n(var_c)  # c_to_n: var_c is bogus

    def test_map_var_of_unsupported_validation(self):
        hgvs_c = "NM_003777.3:c.13552_*36del57"
        var_c = self.hp.parse_hgvs_variant(hgvs_c)
        var_g = self.vm.c_to_g(var_c, "NC_000007.13")
        self.assertEqual(str(var_g), "NC_000007.13:g.21940852_21940908del")

    def test_map_to_unknown_p_effect(self):
        hgvs_c = "NM_020975.4:c.625+9C>T"
        var_c = self.hp.parse_hgvs_variant(hgvs_c)
        var_p = self.vm.c_to_p(var_c)
        self.assertEqual(str(var_p), "NP_066124.1:p.?")

    def test_map_of_c_out_of_cds_bound(self):
        hgvs_c = "NM_145901.2:c.343T>C"
        var_c = self.hp.parse_hgvs_variant(hgvs_c)
        with self.assertRaises(HGVSInvalidVariantError):
            self.vm.c_to_p(var_c)

    def test_map_of_dup_at_cds_end(self):
        hgvs_c = "NM_001051.2:c.1257dupG"
        var_c = self.hp.parse_hgvs_variant(hgvs_c)
        var_p = self.vm.c_to_p(var_c)
        self.assertEqual(str(var_p), "NP_001042.1:p.(Ter419Ter)")

    def test_map_of_c_out_of_reference_bound(self):
        hgvs_c = "NM_000249.3:c.-73960_*46597del"
        var_c = self.hp.parse_hgvs_variant(hgvs_c)
        with pytest.raises(HGVSError, match="coordinate is out of bounds"):
            self.vm.c_to_p(var_c)

    def test_map_of_ins_three_prime_utr(self):
        hgvs_c = "NM_004985.4:c.567_*1insCCC"
        var_c = self.hp.parse_hgvs_variant(hgvs_c)
        var_p = self.vm.c_to_p(var_c)
        self.assertEqual(str(var_p), "NP_004976.2:p.?")

    def test_map_of_dup_three_prime_utr(self):
        hgvs_c = "NM_153223.3:c.2959_*1dup"
        var_c = self.hp.parse_hgvs_variant(hgvs_c)
        var_p = self.vm.c_to_p(var_c)
        self.assertEqual(str(var_p), "NP_694955.2:p.?")


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__]))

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
