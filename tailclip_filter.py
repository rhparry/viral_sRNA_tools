#!/usr/bin/env python3
"""
tailclip_filter.py v2.6  (strand-aware fix of v2.5)
I would reccomend the use of filter_nta.py which segments into 5' and or 3' NTA bams.
Edits from v2.5
----------------------
v2.5 decided everything from cig[-1] (the LAST CIGAR operation) and from seq[-clip_len:] (the RIGHT end of SEQ). Both of those are in REFERENCE orientation, not read orientation.
For a reverse-strand alignment, the read runs right-to-left along the genome:
    genome  ---------------------------------->
    fwd read      [====aligned====]TTT   <- 3' tail is the LAST cigar op
    rev read   AAA[====aligned====]      <- 3' tail is the FIRST cigar op

Consequences in v2.5:
  1. Reverse reads carrying a real 3' NTA had that tail at cig[0], so cig[-1] was not a clip, and they were written to noClip.bam. -> noClip.bam was full of NTA reads.
  2. Reverse reads that DID reach the classifier were measured at the wrong end: seq[-clip_len:] is their 5' end, and ref.fetch(reference_end, ...) is the genome past their 5' end. The reverse_complement() afterwards flipped sequence that had already been taken from the wrong end.

LIMITATIONS for future Rhys
----------------------------------------------------
This script detects NTAs only as SOFT CLIPS. If your BAM is end-to-end aligned (bowtie2 default, bwa, etc.) a short NTA usually appears as terminal MISMATCHES, not a clip -- there is no clip, so the read goes to noClip.bam even though it carries an addition. Use --local, or add the MD-tag fallback
(see parse_md_terminal below, which is provided but off by default).

USAGE:
    tailclip_filter.py <input.bam> <noClip.bam> <withClip.bam> <reference.fa> [output_prefix] [--use-md]

REQUIREMENTS:
    - reference FASTA indexed with `samtools faidx`
    - BAM aligned to that same reference
"""

import sys
import re
import pysam
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import logomaker as lm
from collections import Counter
from pysam import FastaFile

bases = ['A', 'C', 'G', 'T']

COLOR_SCHEME = {
    'A': '#FDB863',
    'C': '#5E3C99',
    'G': '#E66101',
    'T': '#4393C3',
}


def reverse_complement(seq):
    return seq.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]


def parse_md_terminal(md, at_end=True):
    """Number of terminal mismatches encoded at one end of an MD tag.

    MD is a run-length of matches with mismatched REFERENCE bases inline, so a
    mismatch sitting at the very end appears as <digits><BASE>0, and a run of
    them as 0<B>0<B>0. A deletion (^) terminates the scan.
    Only used when --use-md is passed.
    """
    if not md:
        return 0
    n = 0
    if at_end:
        i = len(md) - 1
        if md[i] != '0':
            return 0
        i -= 1
        while i >= 0 and md[i] in 'ACGTN':
            n += 1
            i -= 1
            if i >= 0 and md[i] == '0':
                i -= 1
            else:
                break
    else:
        if md[0] != '0':
            return 0
        i = 1
        while i < len(md) and md[i] in 'ACGTN':
            n += 1
            i += 1
            if i < len(md) and md[i] == '0':
                i += 1
            else:
                break
    return n


def three_prime_clip(read, use_md=False):
    """Return (clip_len, clip_op) for the read's 3' end, in READ orientation.

    forward strand -> last CIGAR operation
    reverse strand -> first CIGAR operation
    """
    cig = read.cigartuples or []
    if not cig:
        return 0, None
    op, ln = (cig[0] if read.is_reverse else cig[-1])
    if op in (4, 5):
        return ln, op
    if use_md:
        try:
            md = read.get_tag('MD')
        except KeyError:
            return 0, None
        # MD is reference-oriented: the read's 3' end is the LEFT end of the
        # alignment for reverse reads, so scan the opposite end of the tag.
        n = parse_md_terminal(md, at_end=not read.is_reverse)
        if n:
            return n, 4   # treat as a soft-clip-equivalent tail
    return 0, None


def tail_and_reference(read, clip_len, ref):
    """Tail bases and the matching genomic bases, both in READ orientation.

    Returns (tail, ref_seq) with tail[-1] = outermost 3' base, or (None, None).
    """
    seq = read.query_sequence or ''
    if clip_len < 1 or len(seq) < clip_len:
        return None, None
    chrom = read.reference_name

    try:
        if read.is_reverse:
            # 3' end is the LEFT edge: clipped bases are the first clip_len of
            # SEQ, and the genome continues to the LEFT of reference_start.
            start = read.reference_start - clip_len
            if start < 0:
                return None, None
            tail = reverse_complement(seq[:clip_len].upper())
            ref_seq = reverse_complement(ref.fetch(chrom, start, read.reference_start).upper())
        else:
            # 3' end is the RIGHT edge.
            tail = seq[-clip_len:].upper()
            ref_seq = ref.fetch(chrom, read.reference_end,
                                read.reference_end + clip_len).upper()
    except (ValueError, IndexError, KeyError):
        return None, None

    if len(ref_seq) < clip_len or len(tail) < clip_len:
        return None, None
    return tail, ref_seq


def get_logo_matrix(seqs, value_col='Proportion'):
    seqs = [s for s in seqs if all(b in bases for b in s)]
    if not seqs:
        return pd.DataFrame(0.0, index=[], columns=bases)
    k = len(seqs[0])
    matrix = pd.DataFrame(0.0, index=np.arange(k), columns=bases)
    for s in seqs:
        for i, base in enumerate(s):
            matrix.at[i, base] += 1
    matrix = matrix.div(matrix.sum(axis=1), axis=0).fillna(0)
    if value_col == 'BitScore':
        entropy = -(matrix * np.log2(matrix + 1e-10)).sum(axis=1)
        matrix = matrix.mul(np.log2(4) - entropy, axis=0)
    matrix.index = matrix.index.astype(int) + 1
    return matrix


def plot_combined_logos(mono, di, tri, tetra, output_prefix):
    sets = [(mono, 'Mono', 1), (di, 'Di', 2), (tri, 'Tri', 3), (tetra, 'Tetra', 4)]
    widths = [1, 2, 3, 4]
    rel = [w / sum(widths) for w in widths]

    fig = plt.figure(figsize=(14, 6))
    gs = fig.add_gridspec(2, 4, width_ratios=rel)
    axs = np.empty((2, 4), dtype=object)
    for i in range(2):
        for j in range(4):
            axs[i, j] = fig.add_subplot(gs[i, j])

    for col, (seqs, label, length) in enumerate(sets):
        if not seqs:
            axs[0, col].axis('off')
            axs[1, col].axis('off')
            continue
        sub = [s[:length] for s in seqs if len(s) >= length]
        lm.Logo(get_logo_matrix(sub, 'Proportion'), ax=axs[0, col], color_scheme=COLOR_SCHEME)
        lm.Logo(get_logo_matrix(sub, 'BitScore'), ax=axs[1, col], color_scheme=COLOR_SCHEME)
        axs[0, col].set_title(f"{label}-NTA")
        axs[0, col].set_ylabel("Proportion")
        axs[1, col].set_ylabel("Bit Score")
        axs[1, col].set_xlabel("Position")
        pos = list(range(1, length + 1))
        for r in (0, 1):
            axs[r, col].set_xticks(pos)
            axs[r, col].set_xticklabels([str(p) for p in pos])
            axs[r, col].set_xlim(0.5, length + 0.5)

    plt.tight_layout()
    fig.savefig(f"{output_prefix}_nta_combined_logo.svg")
    fig.savefig(f"{output_prefix}_nta_combined_logo.pdf")
    plt.close()


def usage():
    sys.stderr.write(
        "\nUsage: tailclip_filter.py <input.bam> <noClip.bam> <withClip.bam> "
        "<reference.fa> [output_prefix] [--use-md]\n")
    sys.exit(1)


def process(input_bam, no_clip_bam, with_clip_bam, reference_fa, output_prefix, use_md=False):
    sam = pysam.AlignmentFile(input_bam, "rb")
    no_clip = pysam.AlignmentFile(no_clip_bam, "wb", template=sam)
    with_clip = pysam.AlignmentFile(with_clip_bam, "wb", template=sam)
    ref = FastaFile(reference_fa)

    mono, di, tri, tetra = [], [], [], []
    counts = {1: Counter(), 2: Counter(), 3: Counter(), 4: Counter()}
    buckets = {1: mono, 2: di, 3: tri, 4: tetra}

    total = no_clip_count = with_clip_count = 0
    hard_clipped = templated = 0
    by_strand = Counter()

    for read in sam.fetch(until_eof=True):
        if read.is_unmapped:
            continue
        total += 1

        clip_len, clip_op = three_prime_clip(read, use_md=use_md)

        if not clip_len:
            no_clip.write(read)
            no_clip_count += 1
            continue

        with_clip.write(read)
        with_clip_count += 1
        by_strand['rev' if read.is_reverse else 'fwd'] += 1

        if clip_op == 5:            # hard clip: bases absent from SEQ
            hard_clipped += 1
            continue

        tail, ref_seq = tail_and_reference(read, clip_len, ref)
        if tail is None:
            continue

        k = min(4, clip_len)
        # A tail is only an NTA if at least one of its bases disagrees with the
        # genome; an exact match cannot be distinguished from templated sequence.
        if any(tail[-i] != ref_seq[-i] for i in range(1, k + 1)):
            motif = tail[-k:]
            counts[k][motif] += 1
            buckets[k].append(motif)
        else:
            templated += 1

    sam.close(); no_clip.close(); with_clip.close()

    w = sys.stderr.write
    w(f"Total mapped reads : {total}\n")
    w(f"No 3' clip         : {no_clip_count}\n")
    w(f"With 3' clip       : {with_clip_count}"
      f"  (fwd {by_strand['fwd']}, rev {by_strand['rev']})\n")
    w(f"  hard-clipped     : {hard_clipped}  (no SEQ, not classified)\n")
    w(f"  tail matches ref : {templated}  (cannot distinguish from templated)\n\n")

    totals = {k: sum(counts[k].values()) for k in (1, 2, 3, 4)}
    for k, name in ((1, 'Mono'), (2, 'Di'), (3, 'Tri'), (4, 'Tetra')):
        w(f"{name}-NTA: {totals[k]}\n")

    out_tsv = f"{output_prefix}_nta_counts.tsv"
    with open(out_tsv, "w") as out:
        out.write("Type\tSequence\tCount\n")
        for b in bases:
            out.write(f"Mono\t{b}\t{counts[1].get(b, 0)}\n")
        for k, name in ((2, 'Di'), (3, 'Tri'), (4, 'Tetra')):
            for motif, v in sorted(counts[k].items()):
                out.write(f"{name}\t{motif}\t{v}\n")
        out.write("\n")
        for k, name in ((1, 'Mono'), (2, 'Di'), (3, 'Tri'), (4, 'Tetra')):
            out.write(f"Total\t{name}\t{totals[k]}\n")
        out.write(f"Total\tAll\t{sum(totals.values())}\n")

    w(f"\nCounts written to TSV: {out_tsv}\n")
    plot_combined_logos(mono, di, tri, tetra, output_prefix)


if __name__ == '__main__':
    argv = [a for a in sys.argv[1:] if a != '--use-md']
    use_md = '--use-md' in sys.argv
    if len(argv) not in (4, 5):
        usage()
    input_bam, no_clip_bam, with_clip_bam, ref_fa = argv[:4]
    prefix = argv[4] if len(argv) == 5 else with_clip_bam.rsplit('.', 1)[0]
    process(input_bam, no_clip_bam, with_clip_bam, ref_fa, prefix, use_md=use_md)
