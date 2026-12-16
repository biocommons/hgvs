import pytest

from hgvs.exceptions import HGVSInvalidVariantError


@pytest.mark.parametrize(
    ("var_g_str", "var_c_str"),
    [
        # + strand: NM_015888.4 (HOOK1) exon 1, CIGAR 217=1I102=, I base g.60280750 (T)
        # entirely on the I base
        ("NC_000001.10:g.60280750del", "NM_015888.4:c.-40_-39="),
        ("NC_000001.10:g.60280750T>A", "NM_015888.4:c.-40_-39insA"),
        ("NC_000001.10:g.60280750T>C", "NM_015888.4:c.-40_-39insC"),
        ("NC_000001.10:g.60280750dup", "NM_015888.4:c.-40_-39insTT"),
        # crossing into the I base
        ("NC_000001.10:g.60280749_60280750del", "NM_015888.4:c.-39del"),
        ("NC_000001.10:g.60280749_60280750dup", "NM_015888.4:c.-40_-39insTGT"),
        ("NC_000001.10:g.60280748_60280750dup", "NM_015888.4:c.-40_-39insTAGT"),
        ("NC_000001.10:g.60280749_60280750inv", "NM_015888.4:c.-40delinsAC"),
        ("NC_000001.10:g.60280748_60280750inv", "NM_015888.4:c.-40delinsCT"),
        ("NC_000001.10:g.60280749_60280750=", "NM_015888.4:c.-40_-39insT"),
        # crossing out of the I base
        ("NC_000001.10:g.60280750_60280751del", "NM_015888.4:c.-39del"),
        # covering the I base
        ("NC_000001.10:g.60280749_60280751del", "NM_015888.4:c.-40_-39del"),
        # insertions flanking the I base take it into the inserted sequence
        ("NC_000001.10:g.60280749_60280750insA", "NM_015888.4:c.-40_-39insAT"),
        ("NC_000001.10:g.60280750_60280751insA", "NM_015888.4:c.-40_-39insTA"),
        ("NC_000001.10:g.60280749_60280750insGG", "NM_015888.4:c.-39_-38insGTG"),
        ("NC_000001.10:g.60280750_60280751insGG", "NM_015888.4:c.-40_-39insTGG"),
        # insertions one base away from the I base
        ("NC_000001.10:g.60280748_60280749insA", "NM_015888.4:c.-41dup"),
        ("NC_000001.10:g.60280751_60280752insA", "NM_015888.4:c.-39_-38insA"),
        # - strand: NM_001352409.1 (ALG9) exon 1, CIGAR 159=1I71=, I base g.111742146 (G)
        # entirely on the I base
        ("NC_000011.9:g.111742146del", "NM_001352409.1:c.-315_-314="),
        ("NC_000011.9:g.111742146G>A", "NM_001352409.1:c.-315_-314insT"),
        ("NC_000011.9:g.111742146dup", "NM_001352409.1:c.-315_-314insCC"),
        # crossing into the I base
        ("NC_000011.9:g.111742145_111742146del", "NM_001352409.1:c.-314del"),
        ("NC_000011.9:g.111742145_111742146dup", "NM_001352409.1:c.-315_-314insCGC"),
        ("NC_000011.9:g.111742144_111742146dup", "NM_001352409.1:c.-315_-314insCGCC"),
        ("NC_000011.9:g.111742144_111742146inv", "NM_001352409.1:c.-313_-312insG"),
        ("NC_000011.9:g.111742145_111742146=", "NM_001352409.1:c.-315_-314insC"),
        # crossing out of the I base
        ("NC_000011.9:g.111742146_111742147del", "NM_001352409.1:c.-314del"),
        # covering the I base
        ("NC_000011.9:g.111742145_111742147del", "NM_001352409.1:c.-315_-314del"),
        # insertions flanking the I base take it into the inserted sequence
        ("NC_000011.9:g.111742145_111742146insA", "NM_001352409.1:c.-315_-314insCT"),
        ("NC_000011.9:g.111742146_111742147insA", "NM_001352409.1:c.-315_-314insTC"),
        ("NC_000011.9:g.111742145_111742146insGG", "NM_001352409.1:c.-315_-314insCCC"),
        ("NC_000011.9:g.111742146_111742147insGG", "NM_001352409.1:c.-315_-314insCCC"),
        # insertions one base away from the I base
        ("NC_000011.9:g.111742144_111742145insA", "NM_001352409.1:c.-314_-313insT"),
        ("NC_000011.9:g.111742147_111742148insA", "NM_001352409.1:c.-316_-315insT"),
    ],
)
def test_g_to_c_at_i_segment(var_g_str, var_c_str, parser, am37):
    var_g = parser.parse(var_g_str)
    tx_ac = parser.parse(var_c_str).ac
    var_c = am37.g_to_c(var_g, tx_ac)
    assert str(var_c) == var_c_str


@pytest.mark.parametrize(
    ("var_g_str", "var_c_str"),
    [
        # - strand: NM_080759.6 (DACH1) exon 1, CIGAR 653=6I630=, I bases g.72440684_72440689
        # entirely on the I segment; any I bases left over appear as an insertion
        ("NC_000013.10:g.72440684_72440689del", "NM_080759.6:c.218_219="),
        ("NC_000013.10:g.72440684_72440689dup", "NM_080759.6:c.232_243dup"),
        ("NC_000013.10:g.72440684_72440689inv", "NM_080759.6:c.219_220insCGCCGC"),
        ("NC_000013.10:g.72440686del", "NM_080759.6:c.221_222insGGCGG"),
        ("NC_000013.10:g.72440686G>A", "NM_080759.6:c.221_222insTGGCGG"),
        ("NC_000013.10:g.72440686_72440687del", "NM_080759.6:c.221_222insGCGG"),
        ("NC_000013.10:g.72440686_72440687dup", "NM_080759.6:c.223_224insCGGCGGCG"),
        ("NC_000013.10:g.72440686_72440687inv", "NM_080759.6:c.238_243dup"),
        ("NC_000013.10:g.72440686_72440687delinsTT", "NM_080759.6:c.220_221insAAGGCG"),
        # insertions inside and flanking the I segment take all of it
        ("NC_000013.10:g.72440686_72440687insA", "NM_080759.6:c.221_222insTCGGCGG"),
        ("NC_000013.10:g.72440683_72440684insA", "NM_080759.6:c.224_225insTCGGCGG"),
        ("NC_000013.10:g.72440689_72440690insA", "NM_080759.6:c.218_219insTCGGCGG"),
        # covering the I segment
        ("NC_000013.10:g.72440683_72440690del", "NM_080759.6:c.218_219del"),
        ("NC_000013.10:g.72440683_72440690delinsTT", "NM_080759.6:c.218_219delinsAA"),
        # - strand: NM_024815.4 (NUDT18) exon 1, CIGAR 221=1I7=1I53=
        # from one I segment to the next
        ("NC_000008.10:g.21966703_21966711del", "NM_024815.4:c.103_109del"),
        ("NC_000008.10:g.21966703_21966711dup", "NM_024815.4:c.106_109delinsCGTGCGCCCCGTGCG"),
        ("NC_000008.10:g.21966703_21966711inv", "NM_024815.4:c.104_109delinsGCACGGGG"),
        ("NC_000008.10:g.21966703_21966711delinsTT", "NM_024815.4:c.103_109delinsAA"),
        # + strand: NM_138706.3 (B3GNT6) exon 2, CIGAR 946=1I42=1I18=1I1416=, last two I segments
        # from one I segment to the next
        ("NC_000011.9:g.76751585_76751604del", "NM_138706.3:c.989_1006del"),
        ("NC_000011.9:g.76751585_76751604inv", "NM_138706.3:c.989_1006delinsAGCTGCACGCCGAAGGGCCA"),
    ],
)
def test_g_to_c_at_multi_base_i_segment(var_g_str, var_c_str, parser, am37):
    var_g = parser.parse(var_g_str)
    tx_ac = parser.parse(var_c_str).ac
    var_c = am37.g_to_c(var_g, tx_ac)
    assert str(var_c) == var_c_str


@pytest.mark.xfail(
    reason="I bases are dropped when rebuilding the transcript sequence (#985)",
    raises=(AssertionError, HGVSInvalidVariantError),
    strict=True,
)
@pytest.mark.parametrize(
    ("var_g_str", "var_c_str"),
    [
        # - strand: NM_080759.6 (DACH1) exon 1, CIGAR 653=6I630=, I bases g.72440684_72440689
        # crossing into the I segment
        ("NC_000013.10:g.72440683_72440685del", "NM_080759.6:c.241_243dup"),
        ("NC_000013.10:g.72440683_72440685dup", "NM_080759.6:c.235_243dup"),
        ("NC_000013.10:g.72440683_72440685inv", "NM_080759.6:c.218_223dup"),
        ("NC_000013.10:g.72440683_72440685delinsTT", "NM_080759.6:c.222_223insAAGGC"),
        # crossing out of the I segment
        ("NC_000013.10:g.72440688_72440690del", "NM_080759.6:c.218delinsGCGG"),
        ("NC_000013.10:g.72440688_72440690dup", "NM_080759.6:c.220_221insCCGGCGGCG"),
        ("NC_000013.10:g.72440688_72440690inv", "NM_080759.6:c.218_219insGGGCGG"),
        ("NC_000013.10:g.72440688_72440690delinsTT", "NM_080759.6:c.218delinsAAGCGG"),
        # covering the I segment
        ("NC_000013.10:g.72440683_72440690dup", "NM_080759.6:c.225_226insCCGGCGGCGGCGGC"),
        ("NC_000013.10:g.72440683_72440690inv", "NM_080759.6:c.218_219delinsGCCGCCGG"),
    ],
)
def test_g_to_c_partly_on_multi_base_i_segment(var_g_str, var_c_str, parser, am37):
    var_g = parser.parse(var_g_str)
    tx_ac = parser.parse(var_c_str).ac
    var_c = am37.g_to_c(var_g, tx_ac)
    assert str(var_c) == var_c_str
