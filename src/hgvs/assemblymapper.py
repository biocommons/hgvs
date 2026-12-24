from __future__ import annotations

import logging
from typing import TYPE_CHECKING, Any, Literal

from bioutils.sequences import TranslationTable

import hgvs
import hgvs.normalizer
from hgvs.exceptions import (
    HGVSDataNotAvailableError,
    HGVSError,
    HGVSInvalidVariantError,
    HGVSUnsupportedOperationError,
)
from hgvs.utils.position import _nucleotide_positions
from hgvs.variantmapper import VariantMapper

if TYPE_CHECKING:
    from hgvs.alignmentmapper import AlignmentMapper
    from hgvs.dataproviders.interface import Interface
    from hgvs.sequencevariant import SequenceVariant

_logger = logging.getLogger(__name__)


class AssemblyMapper(VariantMapper):
    """Provides simplified variant mapping for a single assembly and
    transcript-reference alignment method.

    AssemblyMapper inherits VariantMapper, which provides all
    projection functionality, and adds:
      * Automatic selection of genomic sequence accession
      * Transcript selection from genomic coordinates
      * Normalization after projection
      * Special handling for PAR regions

    AssemblyMapper is instantiated with an assembly name and
    alt_aln_method. These enable the following conveniences over
    VariantMapper:

    * The assembly and alignment method are used to
      automatically select an appropriate chromosomal reference
      sequence when mapping from a transcript to a genome (i.e.,
      c_to_g(...) and n_to_g(...)).

    * A new method, relevant_trancripts(g_variant), returns a list of
      transcript accessions available for the specified variant. These
      accessions are candidates mapping from genomic to trancript
      coordinates (i.e., g_to_c(...) and g_to_n(...)).

    Note: AssemblyMapper supports only chromosomal references (e.g.,
    NC_000006.11). It does not support contigs or other genomic
    sequences (e.g., NT_167249.1).

    """

    def __init__(
        self,
        hdp: Interface,
        assembly_name: str = hgvs.global_config.mapping.assembly,
        alt_aln_method: str = hgvs.global_config.mapping.alt_aln_method,
        normalize: bool = hgvs.global_config.mapping.normalize,
        prevalidation_level: str | None = hgvs.global_config.mapping.prevalidation_level,
        in_par_assume: str | None = hgvs.global_config.mapping.in_par_assume,
        replace_reference: bool = hgvs.global_config.mapping.replace_reference,
        add_gene_symbol: bool = hgvs.global_config.mapping.add_gene_symbol,
        **kwargs: Any,
    ) -> None:
        """
        :param object hdp: instance of hgvs.dataprovider subclass
        :param bool replace_reference: replace reference (entails additional network access)

        :param str assembly_name: name of assembly ("GRCh38.p5")
        :param str alt_aln_method: genome-transcript alignment method ("splign", "blat", "genewise")
        :param bool normalize: normalize variants
        :param str prevalidation_level: None or Intrinsic or Extrinsic validation before mapping
        :param str in_par_assume: during x_to_g, assume this chromosome name if alignment is ambiguous

        :raises HGVSError subclasses: for a variety of mapping and data lookup failures
        """

        super().__init__(
            hdp=hdp,
            replace_reference=replace_reference,
            prevalidation_level=prevalidation_level,
            add_gene_symbol=add_gene_symbol,
            **kwargs,
        )
        self.assembly_name = assembly_name
        self.alt_aln_method = alt_aln_method
        self.normalize = normalize
        self.in_par_assume = in_par_assume
        self._norm = None
        if self.normalize:
            vm = VariantMapper(
                hdp=hdp,
                replace_reference=replace_reference,
                prevalidation_level=prevalidation_level,
                add_gene_symbol=add_gene_symbol,
            )
            self._norm = hgvs.normalizer.Normalizer(
                hdp,
                alt_aln_method=alt_aln_method,
                validate=False,
                variantmapper=vm,
            )
        self._assembly_map = {
            k: v for k, v in hdp.get_assembly_map(self.assembly_name).items() if k.startswith("NC_")
        }
        self._assembly_accessions = set(self._assembly_map.keys())

    def __repr__(self) -> str:
        return (
            f"{self.__module__}.{type(self).__name__}(alt_aln_method={self.alt_aln_method}, "
            f"assembly_name={self.assembly_name}, normalize={self.normalize}, "
            f"prevalidation_level={self.prevalidation_level}, "
            f"replace_reference={self.replace_reference})"
        )

    # Assembly-specific methods supply the alignment arguments accepted by VariantMapper.
    def g_to_c(self, var_g: SequenceVariant, tx_ac: str) -> SequenceVariant:  # type: ignore[override]
        var_out = super().g_to_c(var_g, tx_ac, alt_aln_method=self.alt_aln_method)
        return self._maybe_normalize(var_out)

    def g_to_n(self, var_g: SequenceVariant, tx_ac: str) -> SequenceVariant:  # type: ignore[override]
        var_out = super().g_to_n(var_g, tx_ac, alt_aln_method=self.alt_aln_method)
        return self._maybe_normalize(var_out)

    def g_to_t(self, var_g: SequenceVariant, tx_ac: str) -> SequenceVariant:  # type: ignore[override]
        var_out = super().g_to_t(var_g, tx_ac, alt_aln_method=self.alt_aln_method)
        return self._maybe_normalize(var_out)

    def c_to_g(
        self, var_c: SequenceVariant, alt_ac: str | None = None, alt_aln_method: str | None = None
    ) -> SequenceVariant:
        """Map a transcript variant to genomic coordinates.

        :param var_c: The transcript variant.
        :param alt_ac: Genomic accession, inferred from the assembly when omitted.
        :param alt_aln_method: Alignment method, defaulting to the mapper configuration.
        :return: The genomic variant, normalized if requested.
        """
        if alt_ac is None:
            alt_ac = self._alt_ac_for_tx_ac(var_c.require_ac())
        if alt_aln_method is None:
            alt_aln_method = self.alt_aln_method

        var_out = super().c_to_g(var_c, alt_ac, alt_aln_method=alt_aln_method)
        return self._maybe_normalize(var_out)

    def n_to_g(
        self, var_n: SequenceVariant, alt_ac: str | None = None, alt_aln_method: str | None = None
    ) -> SequenceVariant:
        """Map a transcript variant to genomic coordinates.

        :param var_n: The transcript variant.
        :param alt_ac: Genomic accession, inferred from the assembly when omitted.
        :param alt_aln_method: Alignment method, defaulting to the mapper configuration.
        :return: The genomic variant, normalized if requested.
        """
        if alt_ac is None:
            alt_ac = self._alt_ac_for_tx_ac(var_n.require_ac())
        if alt_aln_method is None:
            alt_aln_method = self.alt_aln_method

        var_out = super().n_to_g(var_n, alt_ac, alt_aln_method=alt_aln_method)
        return self._maybe_normalize(var_out)

    def t_to_g(
        self, var_t: SequenceVariant, alt_ac: str | None = None, alt_aln_method: str | None = None
    ) -> SequenceVariant:
        """Map a transcript variant to genomic coordinates.

        :param var_t: The transcript variant.
        :param alt_ac: Genomic accession, inferred from the assembly when omitted.
        :param alt_aln_method: Alignment method, defaulting to the mapper configuration.
        :return: The genomic variant, normalized if requested.
        """
        if alt_ac is None:
            alt_ac = self._alt_ac_for_tx_ac(var_t.require_ac())
        if alt_aln_method is None:
            alt_aln_method = self.alt_aln_method

        var_out = super().t_to_g(var_t, alt_ac, alt_aln_method=alt_aln_method)
        return self._maybe_normalize(var_out)

    def t_to_p(self, var_t: SequenceVariant) -> SequenceVariant | Literal["non-coding"]:
        """Return a protein variant, or "non-coding" for non-coding variant types

        CAUTION: Unlike other x_to_y methods that always return
        SequenceVariant instances, this method returns a string when
        the variant type is ``n``.  This is intended as a convenience,
        particularly when looping over ``relevant_transcripts``,
        projecting with ``g_to_t``, then desiring a protein
        representation for coding transcripts.

        """
        if var_t.type == "n":
            return "non-coding"
        if var_t.type == "c":
            return self.c_to_p(var_t)
        raise HGVSInvalidVariantError(
            "Expected a coding (c.) or non-coding (n.) variant; got " + str(var_t)
        )

    def c_to_n(self, var_c: SequenceVariant) -> SequenceVariant:  # type: ignore[override]
        alt_ac = self._alt_ac_for_tx_ac(var_c.require_ac())
        var_out = super().c_to_n(var_c, alt_ac=alt_ac, alt_aln_method=self.alt_aln_method)
        return self._maybe_normalize(var_out)

    def n_to_c(self, var_n: SequenceVariant) -> SequenceVariant:  # type: ignore[override]
        alt_ac = self._alt_ac_for_tx_ac(var_n.require_ac())
        var_out = super().n_to_c(var_n, alt_ac=alt_ac, alt_aln_method=self.alt_aln_method)
        return self._maybe_normalize(var_out)

    def c_to_p(  # type: ignore[override]
        self,
        var_c: SequenceVariant,
        translation_table: TranslationTable = TranslationTable.standard,
    ) -> SequenceVariant:
        alt_ac = self._alt_ac_for_tx_ac(var_c.require_ac())
        var_out = super().c_to_p(
            var_c,
            alt_ac=alt_ac,
            alt_aln_method=self.alt_aln_method,
            translation_table=translation_table,
        )
        return self._maybe_normalize(var_out)

    def relevant_transcripts(self, var_g: SequenceVariant) -> list[str]:
        """return list of transcripts accessions (strings) for given variant,
        selected by genomic overlap"""
        s, e = _nucleotide_positions(var_g)
        tx = self.hdp.get_tx_for_region(
            var_g.require_ac(),
            self.alt_aln_method,
            s.base,
            e.base,
        )
        return [e.tx_ac for e in tx]

    def _alt_ac_for_tx_ac(self, tx_ac: str) -> str:
        """return chromosomal accession for given transcript accession (and
        the_assembly and aln_method setting used to instantiate this
        AssemblyMapper)

        """
        alt_acs = [
            e.alt_ac
            for e in self.hdp.get_tx_mapping_options(tx_ac)
            if e.alt_aln_method == self.alt_aln_method and e.alt_ac in self._assembly_accessions
        ]

        if not alt_acs:
            msg = f"No alignments for {tx_ac} in {self.assembly_name} using {self.alt_aln_method}"
            raise HGVSDataNotAvailableError(msg)

        # TODO: conditional is unnecessary; remove
        if len(alt_acs) > 1:
            names = {self._assembly_map[ac] for ac in alt_acs}
            if names != set("XY"):
                alts = ", ".join([f"{ac} ({self._assembly_map[ac]})" for ac in alt_acs])
                msg = (
                    f"Multiple chromosomal alignments for {tx_ac} in {self.assembly_name}"
                    f" using {self.alt_aln_method} (non-pseudoautosomal region) [{alts}]"
                )
                raise HGVSError(msg)

            # assume PAR
            if self.in_par_assume is None:
                msg = (
                    f"Multiple chromosomal alignments for {tx_ac} in {self.assembly_name}"
                    f" using {self.alt_aln_method} (likely pseudoautosomal region)"
                )
                raise HGVSError(msg)

            alt_acs = [ac for ac in alt_acs if self._assembly_map[ac] == self.in_par_assume]
            if len(alt_acs) != 1:
                msg = (
                    f"Multiple chromosomal alignments for {tx_ac} in {self.assembly_name}"
                    f" using {self.alt_aln_method}; in_par_assume={self.in_par_assume} selected {len(alt_acs)} of them"
                )
                raise HGVSError(msg)

        assert len(alt_acs) == 1, "Should have exactly one alignment at this point"
        return alt_acs[0]

    # This convenience method delegates to the cached base method without exposing its controls.
    def _fetch_AlignmentMapper(  # type: ignore[override]
        self, tx_ac: str, alt_ac: str | None = None, alt_aln_method: str | None = None
    ) -> AlignmentMapper:
        """convenience version of VariantMapper._fetch_AlignmentMapper that
        derives alt_ac from transcript, assembly, and alt_aln_method
        used to instantiate the AssemblyMapper instance

        """

        if alt_ac is None:
            alt_ac = self._alt_ac_for_tx_ac(tx_ac)
        if alt_aln_method is None:
            alt_aln_method = self.alt_aln_method
        return super()._fetch_AlignmentMapper(tx_ac, alt_ac, alt_aln_method)

    def _maybe_normalize(self, var: SequenceVariant) -> SequenceVariant:
        """normalize variant if requested, and ignore HGVSUnsupportedOperationError
        This is better than checking whether the variant is intronic because
        future UTAs will support LRG, which will enable checking intronic variants.
        """
        if self.normalize:
            try:
                assert self._norm is not None
                return self._norm.normalize(var)
            except HGVSUnsupportedOperationError as e:
                _logger.info("%s; returning unnormalized variant", e)
                # fall through to return unnormalized variant
        return var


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
