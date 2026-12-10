"""Writes data/: a 20 kb chr1 with no A (every site passes the internal-priming
filter), its .fai, and + / - strand bedgraphs of polyA read ends.

+ strand: a chain of five sites 150 nt apart (5, 20, 3, 30, 4 reads), which
reduce() merges into one cluster (keeps 1451) while NMS keeps 1151 and 1451; and
two tied sites 50 nt apart (both keep the 3'-most, 5051). - strand: three sites
50 nt apart (6, 6, 2 reads); both keep the 3'-most of the tie, 9001.
"""
import os
import random

os.makedirs("data", exist_ok=True)
rnd = random.Random(1)
seq = "".join(rnd.choice("CGT") for _ in range(20000))
with open("data/genome.fa", "w") as f:
    f.write(">chr1\n")
    for i in range(0, len(seq), 60):
        f.write(seq[i:i + 60] + "\n")
with open("data/genome.fa.fai", "w") as f:
    f.write("chr1\t%d\t6\t60\t61\n" % len(seq))
for name, sites in (("pos", [(1001, 5), (1151, 20), (1301, 3), (1451, 30), (1601, 4), (5001, 7), (5051, 7)]),
                    ("neg", [(9001, 6), (9051, 6), (9101, 2)])):
    with open("data/%s.bedgraph" % name, "w") as f:
        for p, n in sites:
            f.write("chr1\t%d\t%d\t%d\n" % (p - 1, p, n))
