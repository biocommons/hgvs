"""Test HGVS parsing, formatting, and grammar synchronization."""

import hashlib
import re
import unittest
from pathlib import Path

import pytest

import hgvs.parsers
from hgvs.exceptions import HGVSParseError


def test_parser_variants_with_gene_names(parser):
    assert parser.parse("NM_01234.5(BOGUS):c.22+1A>T")

    # HGNC approved symbols include non-alphanumeric:
    # dashes     - ADAMTSL4-AS1 or TRL-CAA5-1
    assert parser.parse("NM_01234.5(BOGUS-EXCELLENT):c.22+1A>T")
    assert parser.parse("NM_01234.5(BOGUS-MOST-EXCELLENT):c.22+1A>T")

    # underscore - GTF2H2C_2, APOBEC3A_B, C4B_2
    assert parser.parse("NM_01234.5(BOGUS_EXCELLENT):c.22+1A>T")

    with pytest.raises(hgvs.exceptions.HGVSParseError):
        parser.parse("NM_01234.5(1BOGUS):c.22+1A>T")  # Starts with non-alpha

    with pytest.raises(hgvs.exceptions.HGVSParseError):
        parser.parse("NM_01234.5(-BOGUS):c.22+1A>T")  # Starts with non-alpha

    with pytest.raises(hgvs.exceptions.HGVSParseError):
        parser.parse("NM_01234.5(BOGUS-):c.22+1A>T")  # Ends with non-alpha

    with pytest.raises(hgvs.exceptions.HGVSParseError):
        parser.parse("NM_01234.5(BOGUS/EXCELLENT):c.22+1A>T")  # contains invalid character


def test_parser_variants_with_no_transcript_gene_names(parser):
    """Test it also works with no transcript provided"""

    assert parser.parse("BOGUS:c.22+1A>T")

    # HGNC approved symbols include non-alphanumeric:
    # dashes     - ADAMTSL4-AS1 or TRL-CAA5-1
    assert parser.parse("BOGUS-EXCELLENT:c.22+1A>T")
    assert parser.parse("BOGUS-MOST-EXCELLENT:c.22+1A>T")

    # underscore - GTF2H2C_2, APOBEC3A_B, C4B_2
    assert parser.parse("BOGUS_EXCELLENT:c.22+1A>T")

    with pytest.raises(hgvs.exceptions.HGVSParseError):
        parser.parse("1BOGUS:c.22+1A>T")  # Starts with non-alpha

    with pytest.raises(hgvs.exceptions.HGVSParseError):
        parser.parse("-BOGUS:c.22+1A>T")  # Starts with non-alpha

    with pytest.raises(hgvs.exceptions.HGVSParseError):
        parser.parse("BOGUS-:c.22+1A>T")  # Ends with non-alpha

    with pytest.raises(hgvs.exceptions.HGVSParseError):
        parser.parse("BOGUS/EXCELLENT:c.22+1A>T")  # contains invalid character


def parser_examples(filename: str) -> list[str]:
    """Read active examples from a parser data file."""
    lines = (Path(__file__).parent / "data" / filename).read_text().splitlines()

    return [line for raw in lines if (line := raw.strip()) and not line.startswith("#")]


@pytest.mark.parametrize("variant", parser_examples("gauntlet"))
def test_parser_gauntlet(parser: hgvs.parsers.Parser, variant: str) -> None:
    """Round-trip valid variants without truncating reference sequences."""
    parsed = parser.parse_hgvs_variant(variant)

    assert parsed.format(conf={"max_ref_length": None}) == variant


@pytest.mark.quick
@pytest.mark.parametrize("example", parser_examples("reject"))
def test_parser_reject(parser: hgvs.parsers.Parser, example: str) -> None:
    """Reject invalid variants listed with their reasons."""
    variant, _reason = example.split("\t")

    with pytest.raises(HGVSParseError):
        parser.parse_hgvs_variant(variant)


class Test_Parser(unittest.TestCase):
    """Check parser shortcuts, special protein edits, and generated grammar."""

    longMessage = True

    @classmethod
    def setUpClass(cls):
        cls.parser = hgvs.parsers.Parser()

    def test_parser_parse_shorthand(self):
        v = "NM_01234.5:c.22+1A>T"
        assert self.parser.parse_hgvs_variant(v) == self.parser.parse(v)

    @pytest.mark.quick
    def test_parser_posedit_special(self):
        # See note in grammar about parsing p.=, p.?, and p.0
        self.assertEqual(str(self.parser.parse_p_posedit("0")), "0")
        self.assertEqual(str(self.parser.parse_p_posedit("0?")), "0?")
        # self.assertEqual( str(self.parser.parse_p_posedit("(0)")), "0?" )

        self.assertIsNone(self.parser.parse_p_posedit("?"))

        self.assertEqual(str(self.parser.parse_p_posedit("=")), "=")
        # self.assertEqual( str(self.parser.parse_p_posedit("=?")), "(=)" )
        self.assertEqual(str(self.parser.parse_p_posedit("(=)")), "(=)")

    @pytest.mark.quick
    def test_grammar_and_generated_code_in_sync(self):
        """We generate Python code from the OMeta grammar
        This test checks that the grammar file hasn't changed since we generated the Python code"""

        hgvs_base_dir = Path(__file__).resolve().parent.parent
        grammar_filename = "src/hgvs/parsers/_data/hgvs.pymeta"
        generated_filename = "src/hgvs/parsers/generated/hgvs_grammar.py"

        # Hash the grammar file
        with (hgvs_base_dir / grammar_filename).open("rb") as grammar_f:
            grammar_hash = hashlib.md5(grammar_f.read(), usedforsecurity=False).hexdigest()

        # Read the stored grammar file hash from generated file
        with (hgvs_base_dir / generated_filename).open() as generated_f:
            generated_hash = None
            for line in generated_f:
                if not line.startswith("#"):
                    break
                m = re.match(r".*Grammar hash: ([a-fA-F0-9]{32})", line)
                if m:
                    generated_hash = m.group(1)

            msg = f"Could not retrieve generated hash from {generated_hash}"
            self.assertIsNotNone(generated_hash, msg)

        msg = (
            f"OMeta source '{grammar_filename}' is different than the version used to generate "
            f"Python code '{generated_filename}'. You need to run "
            "'sbin/generate_parser.py' "
        )
        self.assertEqual(generated_hash, grammar_hash, msg)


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
