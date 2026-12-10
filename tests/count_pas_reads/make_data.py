"""Writes data/sites.bed (annotated PAS, 9 columns) and data/reads.bed (bamtobed
BED6, one line per read). Expected counts with the defaults (clusterdist 200,
count_downstream 20) are in expected.bed."""
import os

os.makedirs("data", exist_ok=True)
with open("data/sites.bed", "w") as f:
    f.write("chr1\t999\t1000\tPAS1_AATAAA_0.1\t50\t+\tG1\tGENE1\tUTR3\n"
            "chr1\t1149\t1150\tPAS2_AATAAA_0.1\t50\t+\tG1\tGENE1\tUTR3\n"
            "chr1\t5000\t5001\tPAS3_AATAAA_0.1\t50\t-\tG2\tGENE2\tUTR3\n")
reads = [
    ("chr1", 800, 1000, "+"),   # spliced read ending at site 1 (one line without -split)
    ("chr1", 950, 1100, "+"),   # spans both upstream windows, ends 50 nt before site 2
    ("chr1", 1100, 1160, "+"),  # ends 10 nt past site 2: within count_downstream 20
    ("chr1", 1100, 1180, "+"),  # ends 30 nt past site 2: not counted
    ("chr1", 600, 700, "+"),    # 300 nt before site 1: not counted
    ("chr1", 5049, 5150, "-"),  # 3' end 5050, 49 nt upstream of site 3 on -
    ("chr1", 900, 1000, "-"),   # wrong strand: not counted
]
with open("data/reads.bed", "w") as f:
    for i, (c, a, b, s) in enumerate(reads):
        f.write("%s\t%d\t%d\tr%d\t255\t%s\n" % (c, a, b, i, s))
