#!/usr/bin/env python3
"""Partition mapped BAM records by observed non-templated RNA ends.
This script replaces filter_3end_clipping_updated.py, which mishandled the reverse-strand RC.
Examples::

    python filter_nta.py input.bam no_NTA.bam with_NTA.bam
    python filter_nta.py input.bam no_NTA.bam with_NTA.bam --end 3
    python filter_nta.py input.bam no_NTA.bam with_NTA.bam --split-prefix tails

The default examines both biological ends and retains every mapped alignment,
including secondary and supplementary alignments. Records are copied verbatim;
no sequences, flags, coordinates, CIGARs, or tags are rewritten. Unknown ends are
reported separately, never silently treated as absence of an addition.

``detect_tail(read, reference=None)`` is the reusable algorithm contract. It
accepts a pysam-like alignment and returns a ``TailCall`` with stable fields:
``t5``, ``t3`` (tail strings in original RNA 5'-to-3' orientation), ``assessed5``,
``assessed3``, ``reason5``, and ``reason3``. An unassessed end has an empty tail.
Reasons are documented by REASON_CODES below. A 5' terminal nucleotide is
``t5[0]`` and its dinucleotide is ``t5[:2]``; a 3' terminal nucleotide is
``t3[-1]`` and its dinucleotide is ``t3[-2:]``.

Soft clips are observed overhangs, not proof of non-templated synthesis. Without
FASTA they are called as candidate additions. With --reference, matching genomic
extension next to the alignment is removed from a clip before calling its tail.
Terminal aligned mismatches are likewise candidate additions. MD letters are
reference bases: tail strings always come from the read. A terminal hard clip
or insertion leaves the physical end unknown. Deletions and reference skips
never contribute nucleotides; internal ones delimit a terminal mismatch run.
An entirely mismatched aligned segment without a retained anchor is unresolved.
The stderr JSON includes per-end tail-length, outermost-base, and dinucleotide
counts over every mapped record passing the optional filters. Dinucleotides
require at least two tail bases; single-base tails only enter single-base and
length counts. End subsets and distributions are independent of --end.
"""

from __future__ import annotations

import argparse
from contextlib import ExitStack
from dataclasses import asdict, dataclass
import json
from pathlib import Path
import re
import sys
from typing import Any, Optional


# Numeric operations from the SAM CIGAR specification.
M, I, D, N, S, H, P, EQ, X = range(9)
QUERY_OPS = frozenset((M, I, S, EQ, X))
REF_OPS = frozenset((M, D, N, EQ, X))
BASES = frozenset("ACGT")
COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
REASON_CODES = {
    "match": "The terminal read base matches the reference.",
    "mismatch": "A terminal aligned mismatch run supplies the tail.",
    "softclip": "A terminal soft clip supplies a candidate tail.",
    "softclip_reference": "A soft clip remains after genomic extension is removed.",
    "templated_softclip": "The entire soft clip matches genomic extension.",
    "unmapped": "The record is unmapped.",
    "missing_sequence": "The record has no SEQ.",
    "invalid_cigar": "CIGAR is missing, invalid, or inconsistent with SEQ.",
    "hardclip": "The physical end was hard-clipped and is unavailable.",
    "insertion": "The physical end is an insertion of unresolved origin.",
    "missing_md": "An M operation needs MD or a reference sequence.",
    "invalid_md": "MD is inconsistent with CIGAR.",
    "reference_unavailable": "Required reference bases could not be fetched.",
    "ambiguous_base": "An ambiguous base prevents an exact terminal call.",
    "indel_boundary": "A mismatch run reaches an insertion before a matching base.",
    "unanchored_mismatch": "The entire aligned segment is mismatched, with no retained anchor.",
}


@dataclass(frozen=True)
class TailCall:
    t5: str = ""
    t3: str = ""
    assessed5: bool = False
    assessed3: bool = False
    reason5: str = "invalid_cigar"
    reason3: str = "invalid_cigar"

    def as_dict(self) -> dict[str, Any]:
        return asdict(self)


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def _unknown(reason: str) -> TailCall:
    return TailCall(reason5=reason, reason3=reason)


def _get_md(read: Any) -> Optional[str]:
    try:
        value = read.get_tag("MD")
    except (KeyError, AttributeError, ValueError):
        return None
    return value if isinstance(value, str) else None


def _layout(cigar: Any, sequence: str, reference_start: int):
    """Return (op, length, query start, reference start) CIGAR chunks."""
    if not cigar:
        raise ValueError("missing CIGAR")
    chunks = []
    qpos, rpos = 0, reference_start
    for op, length in cigar:
        if op not in range(9) or not isinstance(length, int) or length <= 0:
            raise ValueError("invalid CIGAR operation")
        chunks.append((op, length, qpos, rpos))
        if op in QUERY_OPS:
            qpos += length
        if op in REF_OPS:
            rpos += length
    if qpos != len(sequence) or not any(c[0] in (M, EQ, X) for c in chunks):
        raise ValueError("CIGAR and SEQ disagree")
    # S and H are only legal at physical ends (H outside S).
    useful = [c[0] for c in chunks if c[0] != P]
    core = useful[:]
    for operation in (H, S):
        if core and core[0] == operation:
            core.pop(0)
        if core and core[-1] == operation:
            core.pop()
    if any(op in (H, S) for op in core):
        raise ValueError("internal clipping")
    return chunks


def _md_query_states(md: str, chunks: list) -> Optional[dict[int, str]]:
    """Project MD onto query positions, explicitly consuming CIGAR deletions.

    I/S/H/P and N are absent from MD. A deletion token must consume D, whereas
    match counts and mismatch letters must consume M/= /X. This prevents a
    deleted reference letter from being mistaken for a read-tail nucleotide.
    """
    if not re.fullmatch(r"[0-9]+(?:(?:[A-Z]|\^[A-Z]+)[0-9]+)*", md):
        return None
    tokens = re.findall(r"[0-9]+|\^[A-Z]+|[A-Z]", md)
    segments = [(op, length, qpos) for op, length, qpos, _ in chunks
                if op in (M, EQ, X, D)]
    index = offset = 0
    states: dict[int, str] = {}

    def consume(count: int, state: str) -> bool:
        nonlocal index, offset
        while count:
            if index >= len(segments):
                return False
            op, length, qpos = segments[index]
            deletion = state == "deletion"
            if (op == D) != deletion:
                return False
            amount = min(count, length - offset)
            if not deletion:
                if (op == EQ and state != "match") or (op == X and state not in ("mismatch", "unknown")):
                    return False
                for pos in range(qpos + offset, qpos + offset + amount):
                    states[pos] = state
            count -= amount
            offset += amount
            if offset == length:
                index += 1
                offset = 0
        return True

    for token in tokens:
        if token[0].isdigit():
            okay = consume(int(token), "match")
        elif token[0] == "^":
            okay = consume(len(token) - 1, "deletion")
        else:
            okay = consume(1, "mismatch" if token in BASES else "unknown")
        if not okay:
            return None
    return states if index == len(segments) and offset == 0 else None


def _fetch(reference: Any, name: str, start: int, stop: int) -> Optional[str]:
    if start < 0 or stop < start:
        return None
    try:
        sequence = reference.fetch(name, start, stop).upper()
    except (KeyError, ValueError, OSError, TypeError, AttributeError):
        return None
    return sequence if len(sequence) == stop - start else None


def _softclip_call(sequence: str, chunk: tuple, side: str,
                   reference: Any, name: str) -> tuple[str, bool, str]:
    _, length, qpos, rpos = chunk
    clip = sequence[qpos:qpos + length]
    if any(base not in BASES for base in clip):
        return "", False, "ambiguous_base"
    if reference is None:
        return clip, True, "softclip"
    start, stop = ((rpos - length, rpos) if side == "left"
                   else (rpos, rpos + length))
    flank = _fetch(reference, name, start, stop)
    if flank is None:
        return "", False, "reference_unavailable"
    if any(base not in BASES for base in flank):
        return "", False, "ambiguous_base"
    # Extend the alignment through exact matches, from its boundary outward.
    matched = 0
    pairs = zip(reversed(clip), reversed(flank)) if side == "left" else zip(clip, flank)
    for read_base, ref_base in pairs:
        if read_base != ref_base:
            break
        matched += 1
    tail = (clip[:length - matched] if side == "left" else clip[matched:])
    return tail, True, "softclip_reference" if tail else "templated_softclip"


def detect_tail(read: Any, reference: Any = None) -> TailCall:
    """Assess biological 5' and 3' candidate additions without modifying read.

    ``reference`` may be an open pysam.FastaFile or an object implementing
    ``fetch(contig, start, stop)``. M operations use MD when valid; FASTA is a
    fallback for missing or invalid MD. Explicit =/X are usable without MD.
    The first matched read base terminates an aligned mismatch run. Internal
    D/N delimit it; reaching I makes the complete tail unresolved.
    """
    if getattr(read, "is_unmapped", False):
        return _unknown("unmapped")
    sequence = getattr(read, "query_sequence", None)
    if not sequence:
        return _unknown("missing_sequence")
    sequence = sequence.upper()
    try:
        chunks = _layout(getattr(read, "cigartuples", None), sequence,
                         getattr(read, "reference_start", 0))
    except (TypeError, ValueError):
        return _unknown("invalid_cigar")
    md = _get_md(read)
    md_states = _md_query_states(md, chunks) if md is not None else None
    md_reason = "invalid_md" if md is not None else "missing_md"
    name = getattr(read, "reference_name", None)
    states: dict[int, tuple[str, str]] = {}
    for op, length, qpos, rpos in chunks:
        if op not in (M, EQ, X):
            continue
        ref_bases = None
        if op == M and md_states is None and reference is not None:
            ref_bases = _fetch(reference, name, rpos, rpos + length)
        for offset in range(length):
            pos, base = qpos + offset, sequence[qpos + offset]
            if base not in BASES:
                states[pos] = ("unknown", "ambiguous_base")
            elif op in (EQ, X):
                states[pos] = ("match" if op == EQ else "mismatch", "")
            elif md_states is not None:
                state = md_states[pos]
                states[pos] = (state, "ambiguous_base" if state == "unknown" else "")
            elif reference is None:
                states[pos] = ("unknown", md_reason)
            elif ref_bases is None:
                states[pos] = ("unknown", "reference_unavailable")
            elif ref_bases[offset] not in BASES:
                states[pos] = ("unknown", "ambiguous_base")
            else:
                states[pos] = ("match" if base == ref_bases[offset] else "mismatch", "")

    def assess(side: str) -> tuple[str, bool, str]:
        ordered = chunks if side == "left" else list(reversed(chunks))
        ordered = [chunk for chunk in ordered if chunk[0] != P]
        # Hard clips remove the physical end, including any adjacent soft clip.
        if ordered[0][0] == H:
            return "", False, "hardclip"
        if ordered[0][0] == S:
            return _softclip_call(sequence, ordered[0], side, reference, name)
        tail_positions = []
        for op, length, qpos, _ in ordered:
            if op in (D, N):
                if tail_positions:
                    tail = "".join(sequence[p] for p in sorted(tail_positions))
                    return tail, True, "mismatch"
                continue
            if op == I:
                return "", False, "indel_boundary" if tail_positions else "insertion"
            if op in (H, S):
                # This is the opposite physical end after a full mismatch run.
                break
            if op not in (M, EQ, X):
                continue
            positions = (range(qpos, qpos + length) if side == "left"
                         else range(qpos + length - 1, qpos - 1, -1))
            for pos in positions:
                state, reason = states[pos]
                if state == "unknown":
                    return "", False, reason
                if state == "match":
                    tail = "".join(sequence[p] for p in sorted(tail_positions))
                    return tail, True, "mismatch" if tail else "match"
                tail_positions.append(pos)
        tail = "".join(sequence[p] for p in sorted(tail_positions))
        if tail:
            return "", False, "unanchored_mismatch"
        return "", True, "match"

    left, right = assess("left"), assess("right")
    if getattr(read, "is_reverse", False):
        five = (reverse_complement(right[0]), right[1], right[2])
        three = (reverse_complement(left[0]), left[1], left[2])
    else:
        five, three = left, right
    return TailCall(five[0], three[0], five[1], three[1], five[2], three[2])


def classify(call: TailCall, end: str = "any") -> str:
    """Return with_NTA, no_NTA, or unresolved for the requested RNA end(s)."""
    if end not in ("any", "5", "3"):
        raise ValueError("end must be any, 5, or 3")
    chosen = ((call.t5, call.assessed5), (call.t3, call.assessed3))
    if end == "5":
        chosen = chosen[:1]
    elif end == "3":
        chosen = chosen[1:]
    if any(tail for tail, _ in chosen):
        return "with_NTA"
    return "no_NTA" if all(assessed for _, assessed in chosen) else "unresolved"


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("input_bam", type=Path)
    parser.add_argument("no_nta_bam", type=Path)
    parser.add_argument("with_nta_bam", type=Path)
    parser.add_argument("--end", choices=("any", "3", "5"), default="any")
    parser.add_argument("--unresolved-bam", type=Path,
                        help="default: <with_NTA stem>.unresolved.bam")
    parser.add_argument("--split-prefix", type=Path,
                        help="write .5prime.bam, .3prime.bam, and .bothends.bam; inclusive")
    parser.add_argument("--reference", type=Path,
                        help="indexed FASTA for genomic soft-clip checks and missing MD")
    parser.add_argument("--primary-only", action="store_true")
    parser.add_argument("--min-mapq", type=int)
    parser.add_argument("--min-length", type=int, help="minimum stored SEQ length")
    parser.add_argument("--max-length", type=int, help="maximum stored SEQ length")
    args = parser.parse_args(argv)
    if any(value is not None and value < 0
           for value in (args.min_mapq, args.min_length, args.max_length)):
        parser.error("MAPQ and length limits must be nonnegative")
    if (args.min_length is not None and args.max_length is not None
            and args.min_length > args.max_length):
        parser.error("minimum length exceeds maximum length")
    unresolved = args.unresolved_bam or args.with_nta_bam.with_name(
        args.with_nta_bam.stem + ".unresolved.bam")
    paths = {"no_NTA": args.no_nta_bam, "with_NTA": args.with_nta_bam,
             "unresolved": unresolved}
    if args.split_prefix is not None:
        for name in ("5prime", "3prime", "bothends"):
            paths[name] = Path(str(args.split_prefix) + "." + name + ".bam")
    resolved_paths = [path.resolve() for path in paths.values()]
    if len(set(resolved_paths)) != len(resolved_paths):
        parser.error("output paths must be distinct")
    if args.input_bam.resolve() in resolved_paths:
        parser.error("an output path would overwrite the input BAM")
    try:
        import pysam
    except ImportError:
        parser.error("pysam is required: install it with python -m pip install pysam")
    counts = {"input_records": 0, "unmapped_skipped": 0, "filtered_skipped": 0,
              "no_NTA": 0, "with_NTA": 0, "unresolved": 0,
              "5prime": 0, "3prime": 0, "bothends": 0}
    for statistic in ("tail_length_counts", "terminal_base_counts", "dinucleotide_counts"):
        counts[statistic] = {"5prime": {}, "3prime": {}}
    with ExitStack() as stack:
        source = stack.enter_context(pysam.AlignmentFile(str(args.input_bam), "rb"))
        reference = (stack.enter_context(pysam.FastaFile(str(args.reference)))
                     if args.reference is not None else None)
        writers = {name: stack.enter_context(pysam.AlignmentFile(str(path), "wb", template=source))
                   for name, path in paths.items()}
        for read in source.fetch(until_eof=True):
            counts["input_records"] += 1
            if read.is_unmapped:
                counts["unmapped_skipped"] += 1
                continue
            length = read.query_length
            excluded = (
                (args.primary_only and (read.is_secondary or read.is_supplementary))
                or (args.min_mapq is not None and read.mapping_quality < args.min_mapq)
                or (args.min_length is not None and (length is None or length < args.min_length))
                or (args.max_length is not None and (length is None or length > args.max_length))
            )
            if excluded:
                counts["filtered_skipped"] += 1
                continue
            call = detect_tail(read, reference)
            for end_name, tail in (("5prime", call.t5), ("3prime", call.t3)):
                if not tail:
                    continue
                observed = (("tail_length_counts", str(len(tail))),
                            ("terminal_base_counts", tail[0] if end_name == "5prime" else tail[-1]))
                for statistic, key in observed:
                    histogram = counts[statistic][end_name]
                    histogram[key] = histogram.get(key, 0) + 1
                if len(tail) >= 2:
                    motif = tail[:2] if end_name == "5prime" else tail[-2:]
                    histogram = counts["dinucleotide_counts"][end_name]
                    histogram[motif] = histogram.get(motif, 0) + 1
            category = classify(call, args.end)
            writers[category].write(read)
            counts[category] += 1
            # Inclusive biological-end subsets, independent of --end selection.
            for name, selected in (("5prime", bool(call.t5)),
                                   ("3prime", bool(call.t3)),
                                   ("bothends", bool(call.t5 and call.t3))):
                if selected:
                    counts[name] += 1
                    if name in writers:
                        writers[name].write(read)
    counts["output_paths"] = {name: str(path) for name, path in paths.items()}
    print(json.dumps(counts, sort_keys=True), file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
