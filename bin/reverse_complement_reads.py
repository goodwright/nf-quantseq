#!/usr/bin/env python3
"""Turn antisense QuantSeq REV reads into sense reads that end in poly(A).

Standard QuantSeq REV libraries sequenced with the Illumina read 1 primer (rather
than Lexogen's custom sequencing primer) give reads that start with poly(T),
often after 1-3 extra bases, followed by the antisense of the transcript's 3' end.
The pipeline expects sense reads ending in poly(A), so this script:

1. removes up to --max_lead bases (none of them T) that sit before a run of at
   least --min_t Ts at the start of a read, and
2. reverse-complements every read (and reverses its qualities).

Reads without a leading poly(T) are reverse-complemented unchanged.

Usage: reverse_complement_reads.py --input in.fastq.gz --output out.fastq.gz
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
    parser.add_argument("--max_lead", type=int, default=3,
                        help="Max non-T bases removed before a leading poly(T) (default 3)")
    parser.add_argument("--min_t", type=int, default=5,
                        help="Min Ts that count as a leading poly(T) (default 5)")
    args = parser.parse_args()

    lead = re.compile("^[ACGN]{1,%d}(?=T{%d})" % (args.max_lead, args.min_t)) if args.max_lead > 0 else None
    starts_t = "T" * args.min_t

    n = n_polyt = n_lead = 0
    with gzip.open(args.input, "rt") as fin, gzip.open(args.output, "wt", compresslevel=4) as fout:
        while True:
            header = fin.readline()
            if not header:
                break
            seq = fin.readline().rstrip("\n")
            plus = fin.readline()
            qual = fin.readline().rstrip("\n")
            if not qual and seq:
                sys.exit(f"Truncated FASTQ record at read {n + 1}")
            n += 1
            if lead is not None:
                m = lead.match(seq)
                if m:
                    cut = m.end()
                    seq, qual = seq[cut:], qual[cut:]
                    n_lead += 1
            if seq.startswith(starts_t):
                n_polyt += 1
            fout.write(header)
            fout.write(seq.translate(COMPLEMENT)[::-1] + "\n")
            fout.write("+\n")
            fout.write(qual[::-1] + "\n")

    pct = (lambda x: 100 * x / n if n else 0)
    print(f"Reads: {n}")
    print(f"Leading bases removed before poly(T): {n_lead} ({pct(n_lead):.1f}%)")
    print(f"Reads starting with poly(T) (>= {args.min_t} T) after that: {n_polyt} ({pct(n_polyt):.1f}%)")
    print("All reads reverse-complemented")


if __name__ == "__main__":
    main()
