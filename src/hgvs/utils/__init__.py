from __future__ import annotations

import re
from collections.abc import Sequence
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from hgvs.dataproviders.models import TranscriptExon


def build_tx_cigar(exons: Sequence[TranscriptExon], strand: int) -> str | None:
    """builds a single CIGAR string representing an alignment of the
    transcript sequence to a reference sequence, including introns.
    The input exons are expected to be in transcript order, and the
    resulting CIGAR is also in transcript order.

    >>> build_tx_cigar([], 1) is None
    True
    """
    cigarelem_re = re.compile(r"\d+[=DIMNX]")

    def _reverse_cigar(c: str) -> str:
        return "".join(reversed(cigarelem_re.findall(c)))

    if len(exons) == 0:
        return None

    # flip orientation of all CIGARs if on - strand
    cigars = []
    for exon in exons:
        if exon.cigar is None:
            msg = "Cannot build a transcript alignment without an exon CIGAR"
            raise ValueError(msg)
        cigars.append(_reverse_cigar(exon.cigar) if strand == -1 else exon.cigar)

    tx_cigar = [cigars[0]]  # exon 1
    for i in range(1, len(cigars)):  # and intron + exon pairs thereafter
        intron = str(exons[i].alt_start_i - exons[i - 1].alt_end_i) + "N"
        tx_cigar += [intron, cigars[i]]

    tx_cigar_str = "".join(tx_cigar)

    return tx_cigar_str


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
