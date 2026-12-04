#!/usr/bin/env python3
"""Prepare read 1 of 3' end libraries so reads are sense and end at the polyA site.

Steps, in order, each optional:

1. --umi_length N: move the first N bases (a UMI) into the read name as
   "<name>_<UMI>", the form umi_tools dedup reads after alignment.
2. --clip_5p N: remove the next N bases (an inline barcode, spacer or linker).
3. --max_lead N (with --reverse_complement): remove up to N bases, none of them T,
   that sit before a run of at least --min_t Ts at the start of the read. Standard
   QuantSeq REV libraries sequenced with the Illumina read 1 primer give antisense
   reads that start with poly(T), often after 1-3 extra bases.
4. --reverse_complement: reverse-complement every read (and reverse its qualities),
   so antisense reads become sense reads ending in poly(A), or, for reads that start
   at the polyA site (QuantSeq REV with Lexogen's custom sequencing primer), sense
   reads ending at the polyA site.

Usage: prepare_reads.py --input in.fastq.gz --output out.fastq.gz
           [--umi_length 0] [--clip_5p 0] [--reverse_complement]
           [--max_lead 3] [--min_t 5] > log
"""
import argparse
import gzip
import re
import sys

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--umi_length", type=int, default=0,
                        help="UMI bases at the read start, moved into the read name (default 0)")
    parser.add_argument("--clip_5p", type=int, default=0,
                        help="Bases removed from the read start after the UMI (default 0)")
    parser.add_argument("--reverse_complement", action="store_true",
                        help="Reverse-complement every read")
    parser.add_argument("--max_lead", type=int, default=3,
                        help="With --reverse_complement: max non-T bases removed before a "
                             "leading poly(T) (default 3; 0 turns this off)")
    parser.add_argument("--min_t", type=int, default=5,
                        help="Min Ts that count as a leading poly(T) (default 5)")
    args = parser.parse_args()
    if args.umi_length < 0 or args.clip_5p < 0 or args.max_lead < 0:
        sys.exit("--umi_length, --clip_5p and --max_lead must be >= 0")

    umi_n, clip_n = args.umi_length, args.clip_5p
    rc = args.reverse_complement
    lead = (re.compile("^[ACGN]{1,%d}(?=T{%d})" % (args.max_lead, args.min_t))
            if rc and args.max_lead > 0 else None)
    starts_t = "T" * args.min_t

    n = n_short = n_polyt = n_lead = 0
    with gzip.open(args.input, "rt") as fin, gzip.open(args.output, "wt", compresslevel=4) as fout:
        while True:
            header = fin.readline()
            if not header:
                break
            seq = fin.readline().rstrip("\n")
            fin.readline()
            qual = fin.readline().rstrip("\n")
            if not qual and seq:
                sys.exit(f"Truncated FASTQ record at read {n + 1}")
            n += 1
            header = header.rstrip("\n")
            if umi_n:
                if len(seq) < umi_n:
                    n_short += 1
                    continue
                name, sep, rest = header.partition(" ")
                header = f"{name}_{seq[:umi_n]}{sep}{rest}"
                seq, qual = seq[umi_n:], qual[umi_n:]
            if clip_n:
                seq, qual = seq[clip_n:], qual[clip_n:]
            if lead is not None:
                m = lead.match(seq)
                if m:
                    cut = m.end()
                    seq, qual = seq[cut:], qual[cut:]
                    n_lead += 1
            if seq.startswith(starts_t):
                n_polyt += 1
            if rc:
                seq, qual = seq.translate(COMPLEMENT)[::-1], qual[::-1]
            fout.write(f"{header}\n{seq}\n+\n{qual}\n")

    pct = (lambda x: 100 * x / n if n else 0)
    print(f"Reads: {n}")
    if umi_n:
        print(f"UMI: first {umi_n} bases moved into the read name; "
              f"{n_short} reads shorter than the UMI dropped ({pct(n_short):.1f}%)")
    if clip_n:
        print(f"Clipped: {clip_n} bases from the read start" + (" after the UMI" if umi_n else ""))
    if lead is not None:
        print(f"Leading bases removed before poly(T): {n_lead} ({pct(n_lead):.1f}%)")
    print(f"Reads starting with poly(T) (>= {args.min_t} T) after that: {n_polyt} ({pct(n_polyt):.1f}%)")
    print("All reads reverse-complemented" if rc else "Reads not reverse-complemented")


if __name__ == "__main__":
    main()
