#!/usr/bin/env python3
"""Remove UMI duplicates from a coordinate-sorted BAM of 3' end reads.

Reads are grouped by chromosome, strand and one unclipped end of the alignment (soft-
clipped bases added back, as umi_tools does), and within a
group their UMIs (the last "_" field of the read name, as written by
prepare_reads.py) are clustered with umi_tools' directional method (UMIs one
mismatch apart, where the larger count is at least 2n-1 the smaller, are merged).
One read is kept per cluster: the first read seen with the cluster's most common UMI.

--position start  groups on the 5' end of the read as aligned (strand-aware), as
                  umi_tools dedup does; right for sense reads, whose start is fixed by
                  the priming site (QuantSeq FWD).
--position end    groups on the 3' end of the read as aligned. Use it for
                  reverse-complemented reads (QuantSeq REV): their 3' end is the start
                  of original read 1, the polyA site, while their 5' end moves with
                  quality and poly(G) trimming of the original read's end.

Only primary, mapped alignments are considered and written. The log has the same
"Input Reads" and "Number of reads out" lines as umi_tools dedup.

Usage: umi_dedup.py --input in.bam --output out.bam --log out.log [--position start|end]
"""
import argparse
import collections
import sys

import pysam
from umi_tools import UMIClusterer


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--log", required=True)
    parser.add_argument("--position", choices=["start", "end"], default="start")
    args = parser.parse_args()
    use_end = args.position == "end"

    def key(read):
        # Unclipped read ends, as umi_tools uses: soft-clipped bases are added back,
        # so copies of one molecule share a position however STAR clips them
        cig = read.cigartuples
        clip_left = cig[0][1] if cig[0][0] == 4 else 0
        clip_right = cig[-1][1] if cig[-1][0] == 4 else 0
        left = read.reference_start - clip_left
        right = read.reference_end - 1 + clip_right
        five, three = (right, left) if read.is_reverse else (left, right)
        return (read.reference_id, read.is_reverse, three if use_end else five)

    def usable(read):
        return not (read.is_unmapped or read.is_secondary or read.is_supplementary)

    # Pass 1: UMI counts and the first read name per (group, UMI)
    counts = collections.defaultdict(collections.Counter)
    first = {}
    n_in = 0
    with pysam.AlignmentFile(args.input, "rb") as bam:
        for read in bam:
            if not usable(read):
                continue
            n_in += 1
            name = read.query_name
            umi = name.rsplit("_", 1)[-1].encode()
            k = key(read)
            counts[k][umi] += 1
            first.setdefault((k, umi), name)

    clusterer = UMIClusterer(cluster_method="directional")
    keep = set()
    n_groups = 0
    for k, umis in counts.items():
        n_groups += 1
        for cluster in clusterer(dict(umis), threshold=1):
            keep.add(first[(k, cluster[0])])
    del counts, first

    # Pass 2: write the kept reads in input order
    n_out = 0
    with pysam.AlignmentFile(args.input, "rb") as bam, \
            pysam.AlignmentFile(args.output, "wb", template=bam) as out:
        for read in bam:
            if usable(read) and read.query_name in keep:
                out.write(read)
                n_out += 1

    with open(args.log, "w") as log:
        log.write(f"Grouping on the {'3' if use_end else '5'}' end of each aligned read\n")
        log.write(f"Reads: Input Reads: {n_in}\n")
        log.write(f"Positions (chromosome, strand, end): {n_groups}\n")
        log.write(f"Number of reads out: {n_out}\n")
        pct = 100 * (1 - n_out / n_in) if n_in else 0
        log.write(f"Duplicates removed: {n_in - n_out} ({pct:.2f}%)\n")
    sys.stdout.write(open(args.log).read())


if __name__ == "__main__":
    main()
