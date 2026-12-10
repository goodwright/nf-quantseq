"""Tests for bin/count_pas_reads.py: each read counted once, at its 3' end.

Run with: python3 -m unittest discover -s tests -v
"""
import os
import random
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "..", "bin", "count_pas_reads.py")

# Annotated PAS BED (9 columns); 1-nt sites, 0-based starts.
# + strand: sites at 1-based 1000 and 1150 (150 nt apart, so their 200 nt upstream
# windows overlap); - strand: sites at 5001 and 5101.
SITES = [
    ("chr1", 999, 1000, "PAS1_AATAAA_0.1", "50", "+", "G1", "GENE1", "UTR3"),
    ("chr1", 1149, 1150, "PAS2_AATAAA_0.1", "50", "+", "G1", "GENE1", "UTR3"),
    ("chr1", 5000, 5001, "PAS3_AATAAA_0.1", "50", "-", "G2", "GENE2", "UTR3"),
    ("chr1", 5100, 5101, "PAS4_AATAAA_0.1", "50", "-", "G2", "GENE2", "UTR3"),
]


def run(sites, reads, upstream=200, downstream=20):
    with tempfile.TemporaryDirectory() as d:
        s, r = os.path.join(d, "sites.bed"), os.path.join(d, "reads.bed")
        with open(s, "w") as f:
            f.writelines("\t".join(map(str, x)) + "\n" for x in sites)
        with open(r, "w") as f:
            f.writelines("%s\t%d\t%d\tread%d\t255\t%s\n" % (c, a, b, i, st) for i, (c, a, b, st) in enumerate(reads))
        p = subprocess.run([sys.executable, SCRIPT, "--sites", s, "--reads", r, "--upstream", str(upstream),
                            "--downstream", str(downstream)], check=True, capture_output=True, text=True)
    rows = [l.split("\t") for l in p.stdout.splitlines()]
    stats = dict(l.split("\t") for l in p.stderr.splitlines())
    return {r[3]: int(r[-1]) for r in rows}, rows, stats


def bedtools_window_split(sites, blocks, upstream=200):
    """What the old counting did: `bedtools window -l upstream -r 0 -sw -sm -c` over
    read blocks (bamtobed -split): every block overlapping a site's upstream window."""
    out = {}
    for c, s0, e, name, _, strand, *_ in sites:
        s0, e = int(s0), int(e)
        lo, hi = (s0 - upstream, e) if strand == "+" else (s0, e + upstream)
        out[name] = sum(1 for bc, a, b, bs in blocks if bc == c and bs == strand and a < hi and b > lo)
    return out


class CountTest(unittest.TestCase):

    def test_format_is_sites_plus_count(self):
        _, rows, _ = run(SITES, [("chr1", 900, 1000, "+")])
        self.assertEqual([r[:9] for r in rows], [list(map(str, s)) for s in SITES])
        self.assertEqual([len(r) for r in rows], [10] * 4)

    def test_read_spanning_two_windows_counts_once(self):
        # 1-based 951-1100: overlaps both upstream windows, ends 100 nt past site 1
        # and 50 nt before site 2, so it belongs to site 2 only
        reads = [("chr1", 950, 1100, "+")]
        counts, _, _ = run(SITES, reads)
        self.assertEqual(counts["PAS1_AATAAA_0.1"], 0)
        self.assertEqual(counts["PAS2_AATAAA_0.1"], 1)
        self.assertEqual(sum(bedtools_window_split(SITES, reads).values()), 2)

    def test_spliced_read_counts_once_at_its_3p_end(self):
        # one alignment, 1-based 801-1000, with an intron: bamtobed -split gives blocks
        # 801-850 and 951-1000. Old counting: twice at site 1 (both blocks in its window)
        # and once at site 2 (second block). Now: once, at site 1 (read end = site 1).
        blocks = [("chr1", 800, 850, "+"), ("chr1", 950, 1000, "+")]
        self.assertEqual(bedtools_window_split(SITES, blocks),
                         {"PAS1_AATAAA_0.1": 2, "PAS2_AATAAA_0.1": 1, "PAS3_AATAAA_0.1": 0, "PAS4_AATAAA_0.1": 0})
        counts, _, _ = run(SITES, [("chr1", 800, 1000, "+")])
        self.assertEqual(counts, {"PAS1_AATAAA_0.1": 1, "PAS2_AATAAA_0.1": 0, "PAS3_AATAAA_0.1": 0, "PAS4_AATAAA_0.1": 0})

    def test_minus_strand_uses_the_read_start(self):
        # - strand read 1-based 5003-5100: its 3' end is 5003, 2 nt past site 3 (5001)
        # along the transcript and 98 nt before site 4 (5101)... upstream of site 4 is
        # to the right on -, so site 4 is behind the read end: nearest is site 3
        counts, _, _ = run(SITES, [("chr1", 5002, 5100, "-")])
        self.assertEqual(counts["PAS3_AATAAA_0.1"], 1)
        self.assertEqual(counts["PAS4_AATAAA_0.1"], 0)
        # read 1-based 5050-5150 on -: 3' end 5050, 51 nt upstream of site 3 -> site 3
        counts, _, _ = run(SITES, [("chr1", 5049, 5150, "-")])
        self.assertEqual(counts["PAS3_AATAAA_0.1"], 1)
        # wrong strand: not counted
        counts, _, stats = run(SITES, [("chr1", 900, 1000, "-")])
        self.assertEqual(sum(counts.values()), 0)
        self.assertEqual(stats["unassigned"], "1")

    def test_downstream_tolerance(self):
        # + read ending 5 nt past site 2 (1155), nothing further downstream
        read = [("chr1", 1100, 1155, "+")]
        self.assertEqual(run(SITES, read, downstream=20)[0]["PAS2_AATAAA_0.1"], 1)
        self.assertEqual(sum(run(SITES, read, downstream=0)[0].values()), 0)
        # 21 and 60 nt past site 2, nothing downstream: not counted
        self.assertEqual(sum(run(SITES, [("chr1", 1100, 1171, "+")])[0].values()), 0)
        self.assertEqual(sum(run(SITES, [("chr1", 1100, 1210, "+")])[0].values()), 0)
        # 20 nt past: counted
        self.assertEqual(run(SITES, [("chr1", 1100, 1170, "+")])[0]["PAS2_AATAAA_0.1"], 1)
        # minus strand, 12 nt past site 3 (read end 4989 on -): counted at site 3
        self.assertEqual(run(SITES, [("chr1", 4988, 5060, "-")])[0]["PAS3_AATAAA_0.1"], 1)
        # 210 nt upstream of site 1: out of reach
        self.assertEqual(sum(run(SITES, [("chr1", 700, 790, "+")])[0].values()), 0)
        # exactly 200 nt upstream of site 1 (1-based end 800): in reach
        self.assertEqual(run(SITES, [("chr1", 700, 800, "+")])[0]["PAS1_AATAAA_0.1"], 1)

    def test_nearest_site_and_ties(self):
        sites = [("chr2", 99, 100, "A", "0", "+"), ("chr2", 129, 130, "B", "0", "+")]
        # end 110: 10 past A, 20 before B -> A
        self.assertEqual(run(sites, [("chr2", 50, 110, "+")])[0], {"A": 1, "B": 0})
        # end 115: 15 past A, 15 before B -> tie, downstream site B
        self.assertEqual(run(sites, [("chr2", 50, 115, "+")])[0], {"A": 0, "B": 1})

    def test_assigned_never_exceeds_reads(self):
        rnd = random.Random(3)
        sites = []
        for i in range(300):
            p = 1000 + i * rnd.randint(60, 400)
            sites.append(("chr3", p - 1, p, "S%d" % i, "0", rnd.choice("+-")))
        sites.sort(key=lambda s: s[1])
        reads, blocks = [], []
        for _ in range(20000):
            st = rnd.choice("+-")
            a = rnd.randint(500, sites[-1][2] + 500)
            if rnd.random() < 0.2:            # spliced: two blocks
                l1, gap, l2 = rnd.randint(10, 50), rnd.randint(50, 2000), rnd.randint(10, 50)
                reads.append(("chr3", a, a + l1 + gap + l2, st))
                blocks += [("chr3", a, a + l1, st), ("chr3", a + l1 + gap, a + l1 + gap + l2, st)]
            else:
                b = a + rnd.randint(40, 100)
                reads.append(("chr3", a, b, st))
                blocks.append(("chr3", a, b, st))
        counts, _, stats = run(sites, reads)
        assigned = sum(counts.values())
        self.assertEqual(assigned, int(stats["assigned"]))
        self.assertLessEqual(assigned, len(reads))
        self.assertEqual(int(stats["reads"]), len(reads))
        old = sum(bedtools_window_split(sites, blocks).values())
        print("\nrandom reads %d: old window counting %d (%.1f%%), now %d (%.1f%%)"
              % (len(reads), old, 100.0 * old / len(reads), assigned, 100.0 * assigned / len(reads)),
              file=sys.stderr)

    def test_overlapping_sites_are_refused(self):
        sites = [("chr2", 99, 110, "A", "0", "+"), ("chr2", 105, 130, "B", "0", "+")]
        with self.assertRaises(subprocess.CalledProcessError):
            run(sites, [("chr2", 50, 110, "+")])


if __name__ == "__main__":
    unittest.main()
