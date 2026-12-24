"""implements an hgvs data provider interface using UTA
(https://github.com/biocommons/uta)

"""

from __future__ import annotations

import contextlib
import inspect
import logging
import os
import re
import weakref
from collections.abc import Iterator, Mapping
from os import PathLike
from pathlib import Path
from typing import Any, Self
from urllib import parse as urlparse

import psycopg
import psycopg.rows
from bioutils.assemblies import make_ac_name_map
from bioutils.digests import seq_md5
from psycopg_pool import ConnectionPool

import hgvs

from ..dataproviders.interface import Interface
from ..exceptions import HGVSDataNotAvailableError, HGVSError
from .models import (
    TranscriptExon,
    TranscriptIdentityInfo,
    TranscriptInfo,
    TranscriptMappingOption,
    TranscriptRegionAlignment,
    TranscriptSimilarity,
)
from .seqfetcher import SeqFetcher

_logger = logging.getLogger(__name__)


def _stage_from_version(version: str) -> str:
    """return "prd", "stg", or "dev" for the given version string.  A value is always returned"""
    if version:
        m = re.match(r"^(?P<xyz>\d+\.\d+\.\d+)(?P<extra>.*)", version)
        if m:
            return "stg" if m.group("extra") else "prd"
    return "dev"


def _get_uta_db_url() -> str:
    """returns UTA DB URL based on environment variables and code version

    * if UTA_DB_URL is set, use that
    * Otherwise, if _UTA_URL_KEY is set, use that as the name of a
      config file entry and use the corresponding URL
    * Otherwise,

    """

    if "UTA_DB_URL" in os.environ:
        return os.environ["UTA_DB_URL"]

    if "_UTA_URL_KEY" in os.environ:
        url_key = os.environ["_UTA_URL_KEY"]
    else:
        sdlc = _stage_from_version(hgvs.__version__ or "")
        url_key = f"public_{sdlc}"
    return hgvs.global_config["uta"][url_key]


def connect(
    db_url: str | None = None,
    pooling: bool = hgvs.global_config.uta.pooling,
    application_name: str | None = None,
    mode: str | None = None,
    cache: str | PathLike[str] | None = None,
) -> UTA_postgresql:
    """Connect to a UTA database instance and return a UTA interface instance.

    :param db_url: URL for database connection. Credentials must be URL-encoded if they contain special characters
    :type db_url: string
    :param pooling: whether to use connection pooling (postgresql only)
    :type pooling: bool
    :param application_name: log application name in connection (useful for debugging; PostgreSQL only)
    :type application_name: str

    When called with an explicit db_url argument, that db_url is used for connecting.

    When called without an explicit argument, the function default is
    determined by the environment variable UTA_DB_URL if it exists, or
    hgvs.datainterface.uta.public_db_url otherwise.

    >>> hdp = connect()
    >>> hdp.schema_version()
    '1.1'

    The format of the db_url is driver://user:pass@host/database/schema (the same
    as that used by SQLAlchemy).  Examples:

    A remote public postgresql database:
        postgresql://anonymous:anonymous@uta.biocommons.org/uta/uta_20170707'

    A local postgresql database:
        postgresql://localhost/uta_dev/uta_20170707

    For postgresql db_urls, pooling=True causes connect to use a
    psycopg_pool.ConnectionPool.
    """

    _logger.debug("connecting to %s...", db_url)

    if db_url is None:
        db_url = _get_uta_db_url()

    if "PYTEST_CURRENT_TEST" in os.environ and "localhost" not in db_url:
        _logger.warning("You are executing tests using remote data (%s)", db_url)

    url = _parse_url(db_url)
    if url.scheme == "postgresql":
        conn = UTA_postgresql(
            url=url, pooling=pooling, application_name=application_name, mode=mode, cache=cache
        )
    else:
        # fell through connection scheme cases
        msg = f"{url.scheme} in {url} is not currently supported"
        raise RuntimeError(msg)
    _logger.info("connected to %s...", db_url)
    return conn


class UTABase(Interface):
    url: ParseResult
    application_name: str | None
    required_version = "1.1"

    def _connect(self) -> None:
        """Connect to the backend before checking the schema."""
        raise NotImplementedError

    def _get_cursor(self, n_retries: int = 1) -> contextlib.AbstractContextManager[Any]:
        """Open a database cursor.

        :param n_retries: Number of reconnection attempts.
        :return: A context manager that closes the cursor on exit.
        """
        raise NotImplementedError

    _queries: dict[str, str] = {  # noqa: RUF012  # Each connection replaces this template.
        "acs_for_protein_md5": """
            select ac
            from seq_anno
            where seq_id=?
            """,
        # TODO: reconcile tx_exons query and build_tx_cigar
        # built_tx_cigar says it expects exons in transcript order,
        # but tx_exons isn't do that (on the - strand).
        "tx_exons": """
            select tx_ac, alt_ac, alt_aln_method, alt_strand, ord,
                tx_start_i, tx_end_i, alt_start_i, alt_end_i, cigar
            from tx_exon_aln_v
            where tx_ac=? and alt_ac=? and alt_aln_method=?
            order by alt_start_i
            """,
        "tx_for_gene": """
            select hgnc, cds_start_i, cds_end_i, tx_ac, alt_ac, alt_aln_method
            from transcript T
            join exon_set ES on T.ac=ES.tx_ac where alt_aln_method != 'transcript' and hgnc=?
            """,
        "alignments_for_region": """
            select tx_ac,alt_ac,alt_strand,alt_aln_method,min(start_i) as start_i,max(end_i) as end_i
            from exon_set ES
            join exon E on ES.exon_set_id=E.exon_set_id
            where alt_ac=?
            group by tx_ac,alt_ac,alt_strand,alt_aln_method
            having min(start_i) < ? and ? <= max(end_i)
            """,
        "tx_identity_info": """
            select distinct(tx_ac), alt_ac, alt_aln_method, cds_start_i, cds_end_i, lengths, hgnc
            from tx_def_summary_v
            where tx_ac=?
            """,
        "tx_info": """
            select hgnc, cds_start_i, cds_end_i, tx_ac, alt_ac, alt_aln_method
            from transcript T
            join exon_set ES on T.ac=ES.tx_ac
            where tx_ac=? and alt_ac=? and alt_aln_method=?
            """,
        "tx_mapping_options": """
            select distinct tx_ac,alt_ac,alt_aln_method
            from tx_exon_aln_v where tx_ac=? and exon_aln_id is not NULL
            """,
        "tx_seq": """
            select seq
            from seq S
            join seq_anno SA on S.seq_id=SA.seq_id
            where ac=?
            """,
        "tx_similar": """
            select tx_ac1, tx_ac2, hgnc_eq, cds_eq, es_fp_eq, cds_es_fp_eq, cds_exon_lengths_fp_eq
            from tx_similarity_v
            where tx_ac1 = ?
            """,
        "tx_to_pro": """
            select * from associated_accessions where tx_ac = ? order by pro_ac desc
            """,
    }

    def __init__(
        self, url: ParseResult, mode: str | None = None, cache: str | PathLike[str] | None = None
    ) -> None:
        self.url = url
        self.seqfetcher = SeqFetcher()
        if mode != "run":
            self._connect()
        super().__init__(mode, cache)

    def __str__(self) -> str:
        return (
            f"{type(self).__name__} <data_version:{self.data_version()}; schema_version:{self.schema_version()}; application_name={self.application_name};"
            f" url={self.url}; sequences-from={self.sequence_source()}>"
        )

    def _fetchone(self, sql: str, *args: Any) -> Mapping[str, Any] | None:
        with self._get_cursor() as cur:
            cur.execute(sql, *args)
            return cur.fetchone()

    def _fetchall(self, sql: str, *args: Any) -> list[Mapping[str, Any]]:
        with self._get_cursor() as cur:
            cur.execute(sql, *args)
            return cur.fetchall()

    ############################################################################
    # Queries

    def data_version(self) -> str | None:
        return self.url.schema

    def schema_version(self) -> str:
        row = self._fetchone("select * from meta where key = 'schema_version'")
        if row is None:
            msg = "UTA schema version not found"
            raise HGVSError(msg)
        return row["value"]

    @staticmethod
    def sequence_source() -> str:
        seqrepo_dir = os.environ.get("HGVS_SEQREPO_DIR")
        seqrepo_url = os.environ.get("HGVS_SEQREPO_URL")
        if seqrepo_dir:
            return seqrepo_dir
        if seqrepo_url:
            return seqrepo_url
        return "seqfetcher"

    def get_seq(self, ac: str, start_i: int | None = None, end_i: int | None = None) -> str:
        return self.seqfetcher.fetch_seq(ac, start_i, end_i)

    def get_acs_for_protein_seq(self, seq: str) -> list[str]:
        """
        returns a list of protein accessions for a given sequence.  The
        list is guaranteed to contain at least one element with the
        MD5-based accession (MD5_01234abc...def56789) at the end of the
        list.
        """
        md5 = seq_md5(seq)
        return [r["ac"] for r in self._fetchall(self._queries["acs_for_protein_md5"], [md5])] + [
            "MD5_" + md5
        ]

    def get_tx_exons(self, tx_ac: str, alt_ac: str, alt_aln_method: str) -> list[TranscriptExon]:
        """
        return transcript exons for supplied accession (tx_ac, alt_ac, alt_aln_method), in reference sequence order

        :param tx_ac: transcript accession with version (e.g., 'NM_000051.3')
        :type tx_ac: str

        :param alt_ac: specific genomic sequence (e.g., NC_000011.4)
        :type alt_ac: str

        :param alt_aln_method: sequence alignment method (e.g., splign, blat)
        :type alt_aln_method: str

        :raises HGVSDataNotAvailableError: if no exons are found for (tx_ac, alt_ac, alt_aln_method)

        # tx_exons = db.get_tx_exons('NM_199425.2', 'NC_000020.10', 'splign')
        # len(tx_exons)
        3

        # tx_exons[0]
        TranscriptExon(tx_ac='NM_199425.2', alt_ac='NC_000020.10',
                       alt_aln_method='splign', alt_strand=-1, ord=2,
                       tx_start_i=786, tx_end_i=1196,
                       alt_start_i=25059178, alt_end_i=25059588, cigar='410=')

        """
        rows = self._fetchall(self._queries["tx_exons"], [tx_ac, alt_ac, alt_aln_method])
        if len(rows) == 0:
            msg = f"No tx_exons for (tx_ac={tx_ac},alt_ac={alt_ac},alt_aln_method={alt_aln_method})"
            raise HGVSDataNotAvailableError(msg)

        exons = [
            TranscriptExon(
                tx_ac=row["tx_ac"],
                alt_ac=row["alt_ac"],
                alt_aln_method=row["alt_aln_method"],
                alt_strand=row["alt_strand"],
                ord=row["ord"],
                tx_start_i=row["tx_start_i"],
                tx_end_i=row["tx_end_i"],
                alt_start_i=row["alt_start_i"],
                alt_end_i=row["alt_end_i"],
                cigar=row["cigar"],
            )
            for row in rows
        ]

        # TODO: Check that end == transcript sequence length (but length N/A in current hdp)
        ex0 = 0 if (exons[0].alt_strand == 1) else -1
        if exons[ex0].tx_start_i != 0:
            msg = (
                "Alignment is incomplete; cannot use transcript for mapping"
                f"(tx_ac={tx_ac},alt_ac={alt_ac},alt_aln_method={alt_aln_method})"
            )
            raise HGVSDataNotAvailableError(msg)
        return exons

    def get_tx_for_gene(self, gene: str) -> list[TranscriptInfo]:
        """
        return transcript info records for supplied gene, in order of decreasing length

        :param gene: HGNC gene name
        :type gene: str
        """
        rows = self._fetchall(self._queries["tx_for_gene"], [gene])
        return [
            TranscriptInfo(
                tx_ac=row["tx_ac"],
                alt_ac=row["alt_ac"],
                alt_aln_method=row["alt_aln_method"],
                cds_start_i=row["cds_start_i"],
                cds_end_i=row["cds_end_i"],
                hgnc=row["hgnc"],
            )
            for row in rows
        ]

    def get_tx_for_region(
        self, alt_ac: str, alt_aln_method: str, start_i: int, end_i: int
    ) -> list[TranscriptRegionAlignment]:
        """
        return transcripts that overlap given region

        :param str alt_ac: reference sequence (e.g., NC_000007.13)
        :param str alt_aln_method: alignment method (e.g., splign)
        :param int start_i: 5' bound of region
        :param int end_i: 3' bound of region
        """

        return self.get_alignments_for_region(
            alt_ac=alt_ac, start_i=start_i, end_i=end_i, alt_aln_method=alt_aln_method
        )

    def get_alignments_for_region(
        self, alt_ac: str, start_i: int, end_i: int, alt_aln_method: str | None = None
    ) -> list[TranscriptRegionAlignment]:
        """
        return transcripts that overlap given region

        :param str alt_ac: reference sequence (e.g., NC_000007.13)
        :param int start_i: 5' bound of region
        :param int end_i: 3' bound of region
        :param str alt_aln_method: OPTIONAL alignment method (e.g., splign)
        """

        rows = self._fetchall(self._queries["alignments_for_region"], [alt_ac, start_i, end_i])
        alignments = [
            TranscriptRegionAlignment(
                tx_ac=row["tx_ac"],
                alt_ac=row["alt_ac"],
                alt_strand=row["alt_strand"],
                alt_aln_method=row["alt_aln_method"],
                start_i=row["start_i"],
                end_i=row["end_i"],
            )
            for row in rows
        ]
        if alt_aln_method is not None:
            alignments = [a for a in alignments if a.alt_aln_method == alt_aln_method]
        return alignments

    def get_tx_identity_info(self, tx_ac: str) -> TranscriptIdentityInfo:
        """returns features associated with a single transcript.

        :param tx_ac: transcript accession with version (e.g., 'NM_199425.2')
        :type tx_ac: str

        :raises HGVSDataNotAvailableError: if the transcript is not found

        # database output
        -[ RECORD 1 ]--+-------------
        tx_ac          | NM_199425.2
        alt_ac         | NM_199425.2
        alt_aln_method | transcript
        cds_start_i    | 283
        cds_end_i      | 1003
        lengths        | {707,79,410}
        hgnc           | VSX1

        """
        rows = self._fetchall(self._queries["tx_identity_info"], [tx_ac])
        if len(rows) == 0:
            msg = f"No transcript definition for (tx_ac={tx_ac})"
            raise HGVSDataNotAvailableError(msg)
        row = rows[0]
        return TranscriptIdentityInfo(
            tx_ac=row["tx_ac"],
            alt_ac=row["alt_ac"],
            alt_aln_method=row["alt_aln_method"],
            cds_start_i=row["cds_start_i"],
            cds_end_i=row["cds_end_i"],
            lengths=row["lengths"],
            hgnc=row["hgnc"],
        )

    def get_tx_info(self, tx_ac: str, alt_ac: str, alt_aln_method: str) -> TranscriptInfo:
        """return a single transcript info for supplied accession (tx_ac, alt_ac, alt_aln_method)

        :param tx_ac: transcript accession with version (e.g., 'NM_000051.3')
        :type tx_ac: str

        :param alt_ac: specific genomic sequence (e.g., NC_000011.4)
        :type alt_ac: str

        :param alt_aln_method: sequence alignment method (e.g., splign, blat)
        :type alt_aln_method: str

        :raises HGVSDataNotAvailableError: if no such alignment exists
        :raises HGVSError: if more than one alignment matches

        # database output
        -[ RECORD 1 ]--+------------
        hgnc           | ATM
        cds_start_i    | 385
        cds_end_i      | 9556
        tx_ac          | NM_000051.3
        alt_ac         | AC_000143.1
        alt_aln_method | splign

        """
        rows = self._fetchall(self._queries["tx_info"], [tx_ac, alt_ac, alt_aln_method])
        if len(rows) == 0:
            msg = f"No tx_info for (tx_ac={tx_ac},alt_ac={alt_ac},alt_aln_method={alt_aln_method})"
            raise HGVSDataNotAvailableError(msg)
        if len(rows) == 1:
            row = rows[0]
            return TranscriptInfo(
                tx_ac=row["tx_ac"],
                alt_ac=row["alt_ac"],
                alt_aln_method=row["alt_aln_method"],
                cds_start_i=row["cds_start_i"],
                cds_end_i=row["cds_end_i"],
                hgnc=row["hgnc"],
            )
        msg = (
            f"Multiple ({len(rows)}) replies for tx_info(tx_ac="
            f"{tx_ac},alt_ac={alt_ac},alt_aln_method={alt_aln_method})"
        )
        raise HGVSError(msg)

    def get_tx_mapping_options(self, tx_ac: str) -> list[TranscriptMappingOption]:
        """Return all transcript alignment sets for a given transcript
        accession (tx_ac); returns empty list if transcript does not
        exist.  Use this method to discovery possible mapping options
        supported in the database

        :param tx_ac: transcript accession with version (e.g., 'NM_000051.3')
        :type tx_ac: str

        # database output
        -[ RECORD 1 ]--+------------
        hgnc           | ATM
        cds_start_i    | 385
        cds_end_i      | 9556
        tx_ac          | NM_000051.3
        alt_ac         | AC_000143.1
        alt_aln_method | splign
        -[ RECORD 2 ]--+------------
        hgnc           | ATM
        cds_start_i    | 385
        cds_end_i      | 9556
        tx_ac          | NM_000051.3
        alt_ac         | NC_000011.9
        alt_aln_method | blat

        """
        rows = self._fetchall(self._queries["tx_mapping_options"], [tx_ac])
        return [
            TranscriptMappingOption(
                tx_ac=row["tx_ac"], alt_ac=row["alt_ac"], alt_aln_method=row["alt_aln_method"]
            )
            for row in rows
        ]

    def get_similar_transcripts(self, tx_ac: str) -> list[TranscriptSimilarity]:
        """Return a list of transcripts that are similar to the given
        transcript, with relevant similarity criteria.

        >> sim_tx = hdp.get_similar_transcripts('NM_001285829.1')
        >> sim_tx[0]
        TranscriptSimilarity(tx_ac1='NM_001285829.1', tx_ac2='ENST00000498907',
                             hgnc_eq=True, cds_eq=False, es_fp_eq=True,
                             cds_es_fp_eq=False, cds_exon_lengths_fp_eq=False)

        where:

        * hgnc_eq means that the transcripts have the same HGNC gene symbol
        * cds_eq means that the CDS sequences are identical
        * es_fp_eq means that the full exon structures are identical
          (i.e., incl. UTR)
        * cds_es_fp_eq means that the cds-clipped portions of the exon
          structures are identical (i.e., ecluding. UTR)
        * cds_exon_lengths_fp_eq means that the cds-clipped exon lengths
          are identical
        * Hint: "es" = "exon set", "fp" = "fingerprint", "eq" = "equal"

        "exon structure" refers to the start and end coordinates on a
        specified reference sequence. Thus, having the same exon
        structure means that the transcripts are defined on the same
        reference sequence and have the same exon spans on that
        sequence.

        """

        rows = self._fetchall(self._queries["tx_similar"], [tx_ac])
        return [
            TranscriptSimilarity(
                tx_ac1=row["tx_ac1"],
                tx_ac2=row["tx_ac2"],
                hgnc_eq=row["hgnc_eq"],
                cds_eq=row["cds_eq"],
                es_fp_eq=row["es_fp_eq"],
                cds_es_fp_eq=row["cds_es_fp_eq"],
                cds_exon_lengths_fp_eq=row["cds_exon_lengths_fp_eq"],
            )
            for row in rows
        ]

    def get_pro_ac_for_tx_ac(self, tx_ac: str) -> str | None:
        """Return the (single) associated protein accession for a given transcript
        accession, or None if not found."""

        rows = self._fetchall(self._queries["tx_to_pro"], [tx_ac])
        try:
            return rows[0]["pro_ac"]
        except IndexError:
            return None

    def get_assembly_map(self, assembly_name: str) -> dict[str, str]:
        """return a list of accessions for the specified assembly name (e.g., GRCh38.p5)"""
        return make_ac_name_map(assembly_name)


class UTA_postgresql(UTABase):
    def __init__(
        self,
        url: ParseResult,
        pooling: bool = hgvs.global_config.uta.pooling,
        application_name: str | None = None,
        mode: str | None = None,
        cache: str | PathLike[str] | None = None,
    ) -> None:
        if url.schema is None:
            msg = f"No schema name provided in {url}"
            raise HGVSError(msg)
        self.application_name = application_name
        self.pooling = pooling
        self._conn: psycopg.Connection | None = None
        self._pool: ConnectionPool | None = None
        # If we're using connection pooling, track the set of DB
        # connections we've seen; on first use we set the schema
        # search path. Use weak references to avoid keeping connection
        # objects alive unnecessarily.
        self._conns_seen: weakref.WeakSet[psycopg.Connection] = weakref.WeakSet()
        super().__init__(url, mode, cache)

    def __del__(self) -> None:
        self.close()

    def close(self) -> None:
        if self.pooling:
            if self._pool is not None:
                self._pool.close()
        elif self._conn is not None:
            self._conn.close()

    def _connect(self) -> None:
        if self.application_name is None:
            st = inspect.stack()
            self.application_name = Path(st[-1][1]).name
        conn_args: dict[str, Any] = {
            "host": self.url.hostname,
            "port": self.url.port,
            "dbname": self.url.database,
            "user": None if self.url.username is None else urlparse.unquote(self.url.username),
            "password": None if self.url.password is None else urlparse.unquote(self.url.password),
            "application_name": self.application_name + "/" + (hgvs.__version__ or "unknown"),
        }
        if self.pooling:
            _logger.info("Using UTA ConnectionPool")
            self._pool = ConnectionPool(
                min_size=hgvs.global_config.uta.pool_min,
                max_size=hgvs.global_config.uta.pool_max,
                kwargs=conn_args,
                open=False,
            )
            self._pool.open()
        else:
            self._conn = psycopg.connect(**conn_args)
            self._conn.autocommit = True
            with self._get_cursor() as cur:
                self._set_search_path(cur)

        self._ensure_schema_exists()

        # remap sqlite's ? placeholders to psycopg's %s
        self._queries = {k: v.replace("?", "%s") for k, v in self._queries.items()}

    def _ensure_schema_exists(self) -> None:
        # N.B. On AWS RDS, information_schema.schemata always returns zero rows
        r = self._fetchone(
            "select exists(SELECT 1 FROM pg_namespace WHERE nspname = %s)", [self.url.schema]
        )
        if r and r["exists"]:
            return
        msg = f"specified schema ({self.url.schema}) does not exist (url={self.url})"
        raise HGVSDataNotAvailableError(msg)

    @contextlib.contextmanager
    def _get_cursor(self, n_retries: int = 1) -> Iterator[Any]:
        """Returns a context manager for obtained from a single or pooled
        connection, and sets the PostgreSQL search_path to the schema
        specified in the connection URL.

        Although *connections* are threadsafe, *cursors* are bound to
        connections and are *not* threadsafe. Do not share cursors
        across threads.

        Use this funciton like this::

            with hdp._get_cursor() as cur:
                # your code

        Do not call this function outside a contextmanager.

        """

        pool = self._pool if self.pooling else None
        n_tries_rem = n_retries + 1
        while n_tries_rem > 0:
            conn = None
            try:
                conn = pool.getconn() if pool is not None else self._conn
                if conn is None:
                    msg = "UTA connection is unavailable"
                    raise HGVSError(msg)

                # autocommit=True obviates closing explicitly
                conn.autocommit = True

                cur = conn.cursor(row_factory=psycopg.rows.dict_row)
                if pool is not None and conn not in self._conns_seen:
                    # this might be a new connection, in which case we
                    # need to set the search path
                    self._set_search_path(cur)
                    self._conns_seen.add(conn)
            except psycopg.OperationalError:
                _logger.warning("Lost connection to %s; attempting reconnect", self.url)
                if pool is not None:
                    if conn is not None:
                        pool.putconn(conn)
                        _logger.warning("Put away pool connection from %s", self.url)
                else:
                    self._connect()
                    _logger.warning("Reconnected to %s", self.url)

                n_tries_rem -= 1
            else:
                break

        else:
            # N.B. Probably never reached
            msg = f"Permanently lost connection to {self.url} ({n_retries} retries)"
            raise HGVSError(msg)

        try:
            yield cur
        finally:
            # contextmanager executes these when context exits
            cur.close()
            if pool is not None:
                pool.putconn(conn)

    def _set_search_path(self, cur: Any) -> None:
        cur.execute(f"set search_path = {self.url.schema},public;")


_SCHEMA_PATH_ELEM_COUNT = 2


class ParseResult(urlparse.ParseResult):
    """Subclass of url.ParseResult that adds database and schema methods,
    and provides stringification.

    """

    def __new__(cls, pr: urlparse.ParseResult) -> Self:
        return tuple.__new__(cls, pr)

    @property
    def database(self) -> str | None:
        path_elems = self.path.split("/")
        return path_elems[1] if len(path_elems) > 1 else None

    @property
    def schema(self) -> str | None:
        path_elems = self.path.split("/")
        return path_elems[2] if len(path_elems) > _SCHEMA_PATH_ELEM_COUNT else None

    def __str__(self) -> str:
        return self.geturl()


def _parse_url(db_url: str) -> ParseResult:
    """parse database connection urls into components

    UTA database connection URLs follow that of SQLAlchemy, except
    that a schema may be optionally specified after the database. The
    skeleton format is:

       driver://user:pass@host/database/schema

    >>> params = _parse_url("driver://user:pass@host:9876/database/schema")

    >>> params.scheme
    u'driver'

    >>> params.hostname
    u'host'

    >>> params.username
    u'user'

    >>> params.password
    u'pass'

    >>> params.database
    u'database'

    >>> params.schema
    u'schema'

    """

    return ParseResult(urlparse.urlparse(db_url))


if __name__ == "__main__":
    import doctest

    doctest.testmod()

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
