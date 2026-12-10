"""Tests for bin/remove_random_priming.py site clustering (--cluster_method).

Run with: python3 -m unittest discover -s tests -v

Set BASE_SCRIPT to another copy of remove_random_priming.py (e.g. the base
branch's) to also check that the default output is byte-identical to it.
"""
import os
import random
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "..", "bin", "remove_random_priming.py")
LIMIT = {"AATAAA": 0.5, "ATTAAA": 0.5, "APA": 0.4, "None": 0.3}


def write_fasta(path, chroms):
    with open(path, "w") as f:
        for name, seq in chroms.items():
            f.write(">%s\n" % name)
            for i in range(0, len(seq), 60):
                f.write(seq[i:i + 60] + "\n")


def write_bedgraph(path, sites):
    """sites: [(chrom, start0, end, reads)]"""
    with open(path, "w") as f:
        for c, s, e, n in sites:
            f.write("%s\t%d\t%d\t%d\n" % (c, s, e, n))


def run(workdir, pos, neg, method=None, script=SCRIPT, clusterdist=200):
    out = os.path.join(workdir, "%s.bed" % (method or "default"))
    cmd = [sys.executable, script, "--bg_pos", pos, "--bg_neg", neg, "--output", out,
           "--minreads", "2", "--pas", "0.5", "--apa", "0.4", "--nopas", "0.3",
           "--clusterdist", str(clusterdist), "--fasta", os.path.join(workdir, "genome.fa"),
           "--no_plots"]
    if method:
        cmd += ["--cluster_method", method]
    subprocess.run(cmd, check=True, capture_output=True)
    return out[:-3] + "filteredunique.bed", out[:-3] + "artefactsannotated.bed"


def read_bed(path):
    with open(path) as f:
        return [l.rstrip("\n").split("\t") for l in f]


def brute_nms(annotated, clusterdist):
    """Reference NMS, written independently of the script: repeatedly keep the
    strongest remaining site (3'-most on ties) and drop every remaining site that
    reduce(min.gapwidth = clusterdist) would merge with it."""
    groups = {}
    for c, s0, e, _, score, strand, _, a, _, pas in read_bed(annotated):
        if float(a) < LIMIT[pas]:
            groups.setdefault((c, strand), []).append((int(s0) + 1, int(e), float(score)))
    kept = set()
    for (c, strand), left in groups.items():
        left = list(left)
        while left:
            if strand == "+":
                best = max(left, key=lambda r: (r[2], r[1]))
            else:
                best = max(left, key=lambda r: (r[2], -r[0]))
            kept.add((c, best[0] - 1, best[1], strand))
            left = [r for r in left
                    if max(r[0] - best[1], best[0] - r[1]) - 1 >= clusterdist]
    return kept


class ChainTest(unittest.TestCase):
    """Five + strand sites 150 nt apart chain into one reduce() cluster."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        d = cls.tmp.name
        rnd = random.Random(1)
        # no A anywhere: A content 0 and no PAS, so every site passes the filter
        seq = "".join(rnd.choice("CGT") for _ in range(20000))
        write_fasta(os.path.join(d, "genome.fa"), {"chr1": seq})
        pos = [("chr1", p - 1, p, n) for p, n in
               [(1001, 5), (1151, 20), (1301, 3), (1451, 30), (1601, 4),   # chain
                (5001, 7), (5051, 7)]]                                       # tie, 50 nt apart
        neg = [("chr1", p - 1, p, n) for p, n in [(9001, 6), (9051, 6), (9101, 2)]]
        cls.pos, cls.neg = os.path.join(d, "pos.bedgraph"), os.path.join(d, "neg.bedgraph")
        write_bedgraph(cls.pos, pos)
        write_bedgraph(cls.neg, neg)
        cls.default = read_bed(run(d, cls.pos, cls.neg)[0])
        cls.reduce = read_bed(run(d, cls.pos, cls.neg, "reduce")[0])
        cls.nms = read_bed(run(d, cls.pos, cls.neg, "nms")[0])

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_default_is_reduce(self):
        self.assertEqual(self.default, self.reduce)

    def test_reduce_keeps_one_site_per_chain(self):
        self.assertEqual([(r[2], r[5]) for r in self.reduce],
                         [("1451", "+"), ("5051", "+"), ("9001", "-")])

    def test_nms_keeps_the_second_peak(self):
        # 1451 (30 reads) suppresses 1301 and 1601; 1151 (20) is 300 nt away and
        # stays, and suppresses 1001. Ties: 3'-most (+: 5051, -: 9001).
        self.assertEqual([(r[2], r[5]) for r in self.nms],
                         [("1151", "+"), ("1451", "+"), ("5051", "+"), ("9001", "-")])
        self.assertEqual([r[1] for r in self.nms if r[5] == "-"], ["9000"])

    def test_nms_names_are_numbered_per_site(self):
        self.assertEqual([r[3].split("_")[0] for r in self.nms], ["PAS1", "PAS2", "PAS3", "PAS4"])


class RandomTest(unittest.TestCase):
    """Random sites (some wider than 1 nt) on random sequence, two chromosomes."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        d = cls.tmp.name
        rnd = random.Random(7)
        chroms = {}
        for name in ("chr2", "chr10"):
            # A-rich stretches so the A-content filter removes some sites
            parts = []
            while sum(map(len, parts)) < 60000:
                alphabet = "AAAACGT" if rnd.random() < 0.3 else "ACGT"
                parts.append("".join(rnd.choice(alphabet) for _ in range(rnd.randint(20, 300))))
            chroms[name] = "".join(parts)[:60000]
        write_fasta(os.path.join(d, "genome.fa"), chroms)

        def sites():
            out = []
            for c in chroms:
                p = 100
                while p < 59800:
                    w = 1 if rnd.random() < 0.8 else rnd.randint(2, 5)
                    out.append((c, p, p + w, rnd.choice([1, 2, 2, 3, 3, 5, 8, 13, 40])))
                    p += w + rnd.randint(1, 260)
            return out
        cls.pos, cls.neg = os.path.join(d, "pos.bedgraph"), os.path.join(d, "neg.bedgraph")
        write_bedgraph(cls.pos, sites())
        write_bedgraph(cls.neg, sites())
        cls.d = d

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_nms_matches_reference(self):
        for dist in (0, 50, 200):
            unique, annotated = run(self.d, self.pos, self.neg, "nms", clusterdist=dist)
            got = {(r[0], int(r[1]), int(r[2]), r[5]) for r in read_bed(unique)}
            self.assertEqual(got, brute_nms(annotated, dist), "clusterdist %d" % dist)

    def test_nms_keeps_at_least_reduce_sites(self):
        reduce = read_bed(run(self.d, self.pos, self.neg, "reduce")[0])
        nms = read_bed(run(self.d, self.pos, self.neg, "nms")[0])
        self.assertGreater(len(nms), len(reduce))
        # every reduce site is the strongest of its cluster, so NMS keeps it too
        self.assertLessEqual({tuple(r[:3]) for r in reduce}, {tuple(r[:3]) for r in nms})

    @unittest.skipUnless(os.environ.get("BASE_SCRIPT"), "BASE_SCRIPT not set")
    def test_default_is_byte_identical_to_base(self):
        base_dir = os.path.join(self.d, "base")
        os.makedirs(base_dir, exist_ok=True)
        os.symlink(os.path.join(self.d, "genome.fa"), os.path.join(base_dir, "genome.fa"))
        for got, want in zip(run(self.d, self.pos, self.neg),
                             run(base_dir, self.pos, self.neg, script=os.environ["BASE_SCRIPT"])):
            with open(got, "rb") as a, open(want, "rb") as b:
                self.assertEqual(a.read(), b.read(), got)


if __name__ == "__main__":
    unittest.main()
