"""Internal utility to display textual representation of variant context

This code requires uta-align and pysam packages, which are NOT part of
a typical hgvs installation because they change periodically in ways
that break dependencies.


Something like this:

(default-2.7)snafu$ ./sbin/hgvs-shell
In [1]: import hgvs.utils.context as huc
In [2]: h = 'NM_000399.3:n.2689_2690insA'
In [3]: v = hp.parse_hgvs_variant(h)
In [4]: vn = hn.normalize(v)
In [5]: print(huc.variant_context_w_alignment(am, vn))
                                              v                               NC_000010.10:g.64572045dupT
NC_000010.10 g 64572025 > ACTCAGGGAGTGATTTTTTTTCTCCATAATAAGGCAACCCA          > 64572065 NC_000010.10:g.64572045dupT
NC_000010.10 g 64572025 < TGAGTCCCTCACTAAAAAAAAGAGGTATTATTCCGTTGGGT          < 64572065 NC_000010.10:g.64572045dupT
                          |||||||||||||-|||||||||||||||||||||||||||          13=1D27=
NM_000399.3  n     2670 < TGAGTCCCTCACT-AAAAAAAGAGGTATTATTCCGTTGGGT          <     2709 NM_000399.3:n.2696dupA
NM_000399.3  c      902 <                                                    <      941 NM_000399.3:c.*928dupA

"""

from __future__ import annotations

import re
from collections.abc import Sequence
from typing import TYPE_CHECKING

from bioutils.sequences import complement

from ..location import Interval, SimplePosition

if TYPE_CHECKING:
    from hgvs.assemblymapper import AssemblyMapper
    from hgvs.sequencevariant import SequenceVariant


def full_house(
    am: AssemblyMapper, var: SequenceVariant, tx_ac: str | None = None
) -> dict[str, SequenceVariant]:
    if var.type == "g":
        var_g = var
        if tx_ac is None:
            rtx = am.relevant_transcripts(var)
            if len(rtx) == 0:
                msg = f"no relevant transcripts for {var.ac}"
                raise RuntimeError(msg)
            if len(rtx) > 1:
                msg = f"{len(rtx)} relevant transcripts for {var.ac}; you need to pick one"
                raise RuntimeError(msg)
            tx_ac = rtx[0]
        var_n = am.g_to_n(var_g, tx_ac)
        var_c = am.n_to_c(var_n)
    elif var.type == "n":
        var_n = var
        var_g = am.n_to_g(var_n)
        var_c = am.n_to_c(var_n)
    elif var.type == "c":
        var_c = var
        var_g = am.c_to_g(var_c)
        var_n = am.c_to_n(var_c)
    var_p = am.c_to_p(var_c)
    return {"g": var_g, "c": var_c, "n": var_n, "p": var_p}


# def variant_context(am, var, margin=20):
#     span = _span(var, margin)
#     span_g = _ival_to_span(fh['g'])
#     span_g[0] -= margin
#     span_g[1] += margin
#     return '\n'.join([
#         seq_line_fmt(var=var,
#                      span=span,
#                      content=am.hdp.get_seq(var.ac, *span),
#                      post=''), pointer_line(var, span)
#     ])


def variant_context_w_alignment(
    am: AssemblyMapper, var: SequenceVariant, margin: int = 20, tx_ac: str | None = None
) -> str:
    """This module is experimental. It requires the uta_align package from pypi."""
    from uta_align.align.algorithms import align, cigar_alignment

    fh = full_house(am, var, tx_ac=tx_ac)
    tm = am._fetch_AlignmentMapper(fh["n"].require_ac(), fh["g"].require_ac(), am.alt_aln_method)
    strand = tm.strand
    span_g = _ival_to_span(fh["g"].posedit.pos)
    span_g = (span_g[0] - margin, span_g[1] + margin)
    ival_g = Interval(SimplePosition(span_g[0]), SimplePosition(span_g[1]))
    ival_n = tm.g_to_n(ival_g)
    assert ival_n.start.offset == 0, "limited to coding variants"
    assert ival_n.end.offset == 0, "limited to coding variants"
    span_n = _ival_to_span(ival_n)
    ival_c = tm.g_to_c(ival_g)
    span_c = _ival_to_span(ival_c)
    seq_gt = am.hdp.get_seq(fh["g"].require_ac(), span_g[0] - 1, span_g[1])
    seq_gb = complement(seq_gt)
    seq_n = am.hdp.get_seq(fh["n"].require_ac(), span_n[0] - 1, span_n[1])
    if strand == 1:
        a = align(seq_gt.encode("ascii"), seq_n.encode("ascii"), b"global", extended_cigar=True)
    else:
        seq_n = "".join(reversed(seq_n))
        a = align(seq_gb.encode("ascii"), seq_n.encode("ascii"), b"global", extended_cigar=True)

    aseq_gt, _ = cigar_alignment(seq_gt, a.query, a.cigar, hide_match=False)
    aseq_gb, aseq_n = cigar_alignment(seq_gb, a.query, a.cigar, hide_match=False)
    aln_str = _reformat_aln_str(cigar_alignment(a.ref, a.query, a.cigar, hide_match=True)[1])
    s_dir = ">" if strand == 1 else "<"

    lines: list[tuple[int, int, str]] = [
        (
            1,
            0,
            seq_line_fmt(
                var=fh["c"],
                span=span_c if strand == 1 else list(reversed(span_c)),
                content="",
                direction=s_dir,
            ),
        ),
        (
            2,
            0,
            seq_line_fmt(
                var=fh["n"],
                span=span_n if strand == 1 else list(reversed(span_n)),
                content=aseq_n,
                direction=s_dir,
            ),
        ),
        (
            3,
            0,
            _line_fmt.format(pre="", content=aln_str, post=a.cigar.to_string(), comment=""),
        ),
        (
            4,
            1,
            seq_line_fmt(var=fh["g"], span=span_g, content=aseq_gt, direction=">"),
        ),
        (
            4,
            2,
            seq_line_fmt(var=fh["g"], span=span_g, content=aseq_gb, direction="<"),
        ),
        (
            5,
            0,
            pointer_line(var=fh["g"], span=span_g),
        ),
    ]
    if strand == -1:
        lines.sort(key=lambda e: (-e[0], e[1]))
    return "\n".join(r[2] for r in lines)


def _ival_to_span(ival: Interval) -> tuple[int, int]:
    return (ival.start.base, ival.end.base)


def _reformat_aln_str(aln_str: str) -> str:
    return re.sub(r"[ACGT]", " ", aln_str.replace(".", "|"))


# pre=[ac c s] d content d post=[end] comment
_line_fmt = "{pre:>30s} {content:45s} {post} {comment}"
_pre_fmt = "{ac:12s} {type:1s} {s:10d} {dir:1s}"
_post_fmt = "{dir:1s} {e:8d}"


def seq_line_fmt(
    var: SequenceVariant, span: Sequence[int], content: str, direction: str = ""
) -> str:
    return _line_fmt.format(
        pre=_pre_fmt.format(ac=var.ac, type=var.type, s=span[0], dir=direction),
        content=content,
        post=_post_fmt.format(dir=direction, e=span[1]),
        comment=str(var),
    )


def pointer_line(var: SequenceVariant, span: Sequence[int]) -> str:
    s0 = span[0]
    o = var.posedit.pos.start.base - s0
    l = var.posedit.pos.end.base - var.posedit.pos.start.base + 1  # noqa: E741
    p = " " * o + "><" if var.posedit.edit.type == "ins" else " " * o + "*" * l
    return _line_fmt.format(pre="", content=p, post="", comment=str(var))


def format_sequence(
    seq: str, start: int | None = None, end: int | None = None, group_size: int = 3
) -> list[str]:
    """print seq from [start, end) in groups of size

           3   6   9  12  15
           |   |   |   |   |
    2001 AAA BBB CCC DDD EEE

    """

    width = 100
    loc_width = 9
    sep = " "
    body_sep = " : "

    start = start or 0
    end = end or len(seq)

    bw = width - loc_width - len(body_sep)
    assert group_size <= bw, "group size must be less than available line width"
    gpl = int((bw + len(sep)) / (group_size + len(sep)))  # groups per line
    gpl = int(gpl / 5) * 5 if gpl > 20 else gpl
    rpl = group_size * gpl
    line_fmt = f"{{l:>{loc_width}s}}{body_sep}{{body}}"
    ge_fmt = f"{{ge:>{group_size}}}"

    blocks = []
    for ls in range(start, end, rpl):
        le = ls + rpl

        groups = [
            ge_fmt.format(ge=str(gs + group_size)[-group_size + 1 :])
            for gs in range(ls, le, group_size)
        ]
        blocks += [line_fmt.format(l="", body=sep.join(groups)) + "\n"]

        groups = [seq[gs : min(gs + group_size, end)] for gs in range(ls, le, group_size)]
        blocks += [line_fmt.format(l=str(ls + 1), body=sep.join(groups)) + "\n"]

        blocks += ["\n"]

    return blocks
