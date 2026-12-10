#!/usr/bin/env python3
"""Count reads at polyA sites, each read once, at its 3' end.

Replaces `bedtools window -a <sites> -b <read blocks> -l <clusterdist> -r 0 -sw -sm -c`,
which counted every read block overlapping a site's upstream window: a read crossing
two windows was counted at both sites, and a spliced read once per block.

Each read is reduced to its 3' end (the last aligned base on its strand: the end on +,
the start on -), the end the polyA coverage step uses (`bedtools genomecov -3`). Reads
are sense by then: antisense libraries (--reverse_complement, --pas_at_read_start)
are reverse-complemented before alignment. The read is then assigned to at most one
site on its strand: the nearest site whose distance from the read end, along the
transcript, is at most --upstream nt with the site downstream of the read end, or at
most --downstream nt with the site upstream of it (the read ends past the site). A
read end inside a site is at distance 0. On equal distances the downstream site wins.

Inputs
  --sites  site BED, any number of columns >= 6 (strand in column 6), e.g. the
           annotated PAS BED (9 columns). Same-strand sites must not overlap.
  --reads  reads BED6 from `bedtools bamtobed` without -split (one line per read)
Output (stdout or --output): the site lines in input order, each with its read count
appended as a last column, as `bedtools window -c` writes it. Summary on stderr.
"""
import argparse
import bisect
import sys


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--sites", required=True)
    p.add_argument("--reads", required=True)
    p.add_argument("--upstream", type=int, required=True,
                   help="Max nt from a read end to a site downstream of it (clusterdist)")
    p.add_argument("--downstream", type=int, default=0,
                   help="Max nt a read may end past a site [default %(default)s]")
    p.add_argument("--output", default="-")
    a = p.parse_args()

    lines, groups = [], {}
    with open(a.sites) as f:
        for line in f:
            if not line.strip() or line.startswith(("track", "browser", "#")):
                continue
            x = line.rstrip("\n").split("\t")
            i = len(lines)
            lines.append(line.rstrip("\n"))
            # 1-based inclusive site span
            groups.setdefault((x[0], x[5]), []).append((int(x[1]) + 1, int(x[2]), i))
    index = {}
    for key, sites in groups.items():
        sites.sort()
        for prev, cur in zip(sites, sites[1:]):
            if cur[0] <= prev[1]:
                sys.exit("overlapping sites on %s %s: %d-%d and %d-%d" % (key + prev[:2] + cur[:2]))
        index[key] = ([s[0] for s in sites], [s[1] for s in sites], [s[2] for s in sites])

    counts = [0] * len(lines)
    n_reads = n_assigned = 0
    up, down = a.upstream, a.downstream
    with open(a.reads) as f:
        for line in f:
            x = line.split("\t", 6)
            if len(x) < 6:
                continue
            n_reads += 1
            strand = x[5].rstrip("\n")
            g = index.get((x[0], strand))
            if g is None:
                continue
            starts, ends, idx = g
            if strand == "+":
                end = int(x[2])                       # 1-based last base
            else:
                end = int(x[1]) + 1
            j = bisect.bisect_right(starts, end) - 1  # last site starting at or before the end
            best = None                               # (distance, site is upstream of the end, index)
            for k in (j, j + 1):
                if k < 0 or k >= len(starts):
                    continue
                s, e = starts[k], ends[k]
                if s <= end <= e:
                    d = 0
                elif strand == "+":
                    d = s - end if end < s else -(end - e)
                else:
                    d = end - e if end > e else -(s - end)
                # d > 0: site downstream of the read end; d < 0: read ends past the site
                if (d >= 0 and d <= up) or (d < 0 and -d <= down):
                    cand = (abs(d), d < 0, idx[k])
                    if best is None or cand < best:
                        best = cand
            if best is not None:
                counts[best[2]] += 1
                n_assigned += 1

    out = sys.stdout if a.output == "-" else open(a.output, "w")
    for line, c in zip(lines, counts):
        out.write("%s\t%d\n" % (line, c))
    if out is not sys.stdout:
        out.close()
    pct = 100.0 * n_assigned / n_reads if n_reads else 0.0
    print("reads\t%d\nassigned\t%d\nunassigned\t%d\npct_assigned\t%.2f\nupstream_nt\t%d\ndownstream_nt\t%d"
          % (n_reads, n_assigned, n_reads - n_assigned, pct, up, down), file=sys.stderr)


if __name__ == "__main__":
    main()
