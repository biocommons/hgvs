import pytest


@pytest.mark.parametrize(
    ("var_g_str", "var_c_str"),
    [
        # + strand: NM_015888.4 exon 1, CIGAR 217=1I102=, I base g.60280750 (T)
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
        # - strand: NM_001352409.1 exon 1, CIGAR 159=1I71=, I base g.111742146 (G)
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
