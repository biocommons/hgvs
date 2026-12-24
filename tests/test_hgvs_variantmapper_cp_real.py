"""Check protein consequences and formatting for coding variants."""

from __future__ import annotations

import csv
import re
from pathlib import Path

import pytest

from hgvs.parsers import Parser
from hgvs.variantmapper import VariantMapper


def extension_cases() -> list[pytest.ParameterSet]:
    """Load complete coding and protein pairs from the extension examples."""
    with (Path(__file__).parent / "data" / "ext.tsv").open() as fh:
        return [
            pytest.param(row["HGVSc"], row["HGVSp"], id=row["id"])
            for row in csv.DictReader(fh, delimiter="\t")
            if not row["id"].startswith("#") and row["HGVSc"] and row["HGVSp"]
        ]


@pytest.mark.parametrize(("coding", "expected"), extension_cases())
def test_c_to_p_ext(parser: Parser, vm: VariantMapper, coding: str, expected: str) -> None:
    """Accept either stop codon spelling in protein extensions."""
    var_c = parser.parse_hgvs_variant(re.sub(r"dup[0-9]+$", "dup", coding))

    actual = str(vm.c_to_p(var_c, expected.partition(":")[0]))

    assert actual in (expected, expected.replace("*", "Ter"))


def test_c_to_p_format(parser: Parser, vm: VariantMapper) -> None:
    """Check both display settings for an uncertain start codon."""
    var_c = parser.parse_hgvs_variant("NM_022464.4:c.3G>A")

    var_p = vm.c_to_p(var_c, "NP_071909.1")

    assert var_p.format() == "NP_071909.1:p.Met1?"
    assert var_p.format(conf={"p_init_met": False}) == "NP_071909.1:p.?"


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
