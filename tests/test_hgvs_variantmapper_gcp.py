"""Check genomic, transcript, and protein mappings against TSV records."""

from __future__ import annotations

import csv
import re
from pathlib import Path

import pytest

from hgvs.parsers import Parser
from hgvs.variantmapper import VariantMapper

DATA = Path(__file__).parent / "data" / "gcp"
DATASETS = [
    # ZCCHC3 -- one exon, + strand
    # reece@[local]/uta_dev=> select hgnc,alt_strand,n_exons,tx_ac,alt_ac,s_cigars,cds_start_i,cds_end_i from bermuda.bermuda_data_mv where tx_ac = "NM_033089.6";
    # ┌────────┬────────────┬─────────┬─────────────┬──────────────┬─────────────┬─────────────┬───────────┐
    # │  hgnc  │ alt_strand │ n_exons │    tx_ac    │    alt_ac    │  s_cigars   │ cds_start_i │ cds_end_i │
    # ├────────┼────────────┼─────────┼─────────────┼──────────────┼─────────────┼─────────────┼───────────┤
    # │ ZCCHC3 │          1 │       1 │ NM_033089.6 │ NC_000020.10 │ 484=3I2275= │          24 │      1236 │
    # └────────┴────────────┴─────────┴─────────────┴──────────────┴─────────────┴─────────────┴───────────┘
    "ZCCHC3-dbSNP",
    # ORAI1 -- two exons, + strand
    # reece@[local]/uta_dev=> select hgnc,alt_strand,n_exons,tx_ac,alt_ac,s_cigars,cds_start_i,cds_end_i from bermuda.bermuda_data_mv where tx_ac = "NM_032790.3";
    # ┌───────┬────────────┬─────────┬─────────────┬──────────────┬──────────────────┬─────────────┬───────────┐
    # │ hgnc  │ alt_strand │ n_exons │    tx_ac    │    alt_ac    │     s_cigars     │ cds_start_i │ cds_end_i │
    # ├───────┼────────────┼─────────┼─────────────┼──────────────┼──────────────────┼─────────────┼───────────┤
    # │ ORAI1 │          1 │       2 │ NM_032790.3 │ NC_000012.11 │ 319=6I177=;1000= │         193 │      1099 │
    # └───────┴────────────┴─────────┴─────────────┴──────────────┴──────────────────┴─────────────┴───────────┘
    "ORAI1-dbSNP",
    # FOLR3 -- multiple exons, + strand
    # reece@[local]/uta_dev=> select hgnc,alt_strand,n_exons,tx_ac,alt_ac,s_cigars,cds_start_i,cds_end_i from bermuda.bermuda_data_mv where tx_ac = "NM_000804.2";
    # ┌───────┬────────────┬─────────┬─────────────┬─────────────┬──────────────────────────────┬─────────────┬───────────┐
    # │ hgnc  │ alt_strand │ n_exons │    tx_ac    │   alt_ac    │           s_cigars           │ cds_start_i │ cds_end_i │
    # ├───────┼────────────┼─────────┼─────────────┼─────────────┼──────────────────────────────┼─────────────┼───────────┤
    # │ FOLR3 │          1 │       5 │ NM_000804.2 │ NC_000011.9 │ 44=;174=;150=2D37=;136=;304= │          50 │       788 │
    # └───────┴────────────┴─────────┴─────────────┴─────────────┴──────────────────────────────┴─────────────┴───────────┘
    # TODO: CORE-158: g-to-c mapped insertions have incorrect interval bounds
    "FOLR3-dbSNP",
    # ADRA2B -- one exon, - strand
    # reece@[local]/uta_dev=> select hgnc,alt_strand,n_exons,tx_ac,alt_ac,s_cigars,cds_start_i,cds_end_i from bermuda.bermuda_data_mv where tx_ac = "NM_000682.5";
    # ┌────────┬────────────┬─────────┬─────────────┬──────────────┬─────────────┬─────────────┬───────────┐
    # │  hgnc  │ alt_strand │ n_exons │    tx_ac    │    alt_ac    │  s_cigars   │ cds_start_i │ cds_end_i │
    # ├────────┼────────────┼─────────┼─────────────┼──────────────┼─────────────┼─────────────┼───────────┤
    # │ ADRA2B │         -1 │       1 │ NM_000682.5 │ NC_000002.11 │ 891=9D2375= │           0 │      1353 │
    # └────────┴────────────┴─────────┴─────────────┴──────────────┴─────────────┴─────────────┴───────────┘
    "ADRA2B-dbSNP",
    # JRK -- multiple exons, - strand
    # reece@[local]/uta_dev=> select hgnc,alt_strand,n_exons,tx_ac,alt_ac,s_cigars,cds_start_i,cds_end_i from bermuda.bermuda_data_mv where tx_ac = "NM_001077527.1";
    # ┌──────┬────────────┬─────────┬────────────────┬──────────────┬───────────────────────┬─────────────┬───────────┐
    # │ hgnc │ alt_strand │ n_exons │     tx_ac      │    alt_ac    │       s_cigars        │ cds_start_i │ cds_end_i │
    # ├──────┼────────────┼─────────┼────────────────┼──────────────┼───────────────────────┼─────────────┼───────────┤
    # │ JRK  │         -1 │       3 │ NM_001077527.1 │ NC_000008.10 │ 52=;1844=2I199=;1483= │         514 │      2185 │
    # └──────┴────────────┴─────────┴────────────────┴──────────────┴───────────────────────┴─────────────┴───────────┘
    # TODO: CORE-157: del26 on -1 strands gets reverse complemented as del62
    "JRK-dbSNP",
    "NEFL-dbSNP",
    "DNAH11-HGMD",
    "DNAH11-dbSNP-NM_003777",
    "DNAH11-dbSNP-NM_001277115",
    "regression",
    "DNAH11-dbSNP",
    "real",
    "noncoding",
]
MARKS = {"regression": [pytest.mark.regression], "DNAH11-dbSNP": [pytest.mark.extra]}


def mapping_cases() -> list[pytest.ParameterSet]:
    """Identify each mapping by dataset, source line, and record ID."""
    cases = []
    for dataset in DATASETS:
        with (DATA / f"{dataset}.tsv").open() as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                if row["id"].startswith("#"):
                    continue

                cases.append(
                    pytest.param(
                        row["HGVSg"],
                        row["HGVSc"],
                        row["HGVSp"],
                        id=f"{dataset}-{reader.line_num}-{row['id']}",
                        marks=MARKS.get(dataset, ()),
                    )
                )

    return cases


def without_deleted_sequence(variant: str) -> str:
    """Ignore optional deleted bases in delins descriptions."""
    return re.sub(r"del\w+ins", "delins", variant)


@pytest.mark.mapping
@pytest.mark.parametrize(("genomic", "transcript", "protein"), mapping_cases())
def test_gxp_mapping(
    parser: Parser, vm: VariantMapper, genomic: str, transcript: str, protein: str | None
) -> None:
    """Check both mapping directions and the protein consequence when supplied."""
    var_g = parser.parse_hgvs_variant(genomic)
    var_x = parser.parse_hgvs_variant(transcript)
    assert var_x.type in {"c", "n"}

    to_transcript = vm.g_to_c if var_x.type == "c" else vm.g_to_n
    mapped_x = to_transcript(var_g, var_x.ac)

    assert without_deleted_sequence(str(mapped_x)) == without_deleted_sequence(str(var_x))

    to_genome = vm.c_to_g if var_x.type == "c" else vm.n_to_g
    mapped_g = to_genome(var_x, var_g.ac)

    assert without_deleted_sequence(str(mapped_g)) == without_deleted_sequence(str(var_g))

    if not protein:
        return

    var_p = parser.parse_hgvs_variant(protein)
    expected = str(var_p)
    mapped_p = vm.c_to_p(var_x, var_p.ac)

    if var_p.posedit and not var_p.posedit.uncertain:
        mapped_p.posedit.uncertain = False

    actual = str(mapped_p)
    if expected.endswith("Ter"):
        actual = re.sub(r"Ter\d+$", "Ter", actual)

    assert actual == expected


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
