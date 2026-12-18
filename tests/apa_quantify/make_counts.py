"""Writes counts/<sample>.bed (10-column PAS count files) for three samples.

G1 (+): four 3' UTR sites; the first and last are weak (12 and 11 reads over the
run), the middle two strong, so first-vs-last distal usage rests on weak sites
while the top-2 measure uses the middle pair.
G2 (-): three sites; 5'->3' order is decreasing position.
G3 (+): two sites with a sample (S3) below --min_gene_reads 10 for the top pair.
G4 (+): the top site (40 reads) and two tied for second (30 each): the tie goes to
the 3'-most site. A stronger intronic site is left out (--utr3_only).
G5 (+): high counts 3 kb apart, so reads x distance passes 2^31 (base gives NA
for weighted_mean_pos_nt and relative_mean_pos; R integers overflow).
G6 (+): a gene with no gene_name (empty column 8), two sites; and one intergenic site.

--no-names: every gene_name empty (a file where fread would guess the column logical).
"""
import os
import sys

SITES = [  # chr, pos, strand, gene, region, reads S1 S2 S3
    ("1", 1000, "+", "G1", "UTR3", (4, 4, 4)),
    ("1", 1500, "+", "G1", "UTR3", (50, 30, 10)),
    ("1", 2000, "+", "G1", "UTR3", (10, 30, 50)),
    ("1", 2500, "+", "G1", "UTR3", (5, 3, 3)),
    ("1", 9000, "-", "G2", "UTR3", (20, 5, 0)),
    ("1", 9500, "-", "G2", "UTR3", (40, 40, 40)),
    ("1", 9900, "-", "G2", "UTR3", (2, 30, 60)),
    ("2", 100, "+", "G3", "UTR3", (30, 30, 2)),
    ("2", 600, "+", "G3", "UTR3", (30, 30, 3)),
    ("2", 5000, "+", "G4", "UTR3", (10, 10, 10)),
    ("2", 5400, "+", "G4", "UTR3", (20, 10, 10)),
    ("2", 5800, "+", "G4", "UTR3", (10, 10, 10)),
    ("2", 7000, "+", "G4", "Intron", (90, 90, 90)),
    ("3", 10000, "+", "G5", "UTR3", (500000, 400000, 3)),
    ("3", 13000, "+", "G5", "UTR3", (1000000, 800000, 4)),
    ("4", 1000, "+", "G6", "UTR3", (20, 10, 5)),
    ("4", 1400, "+", "G6", "UTR3", (10, 20, 30)),
    ("4", 50000, "+", "intergenic", "Intergenic", (15, 15, 15)),
]
NAMES = {"G6": "", "intergenic": "Intergenic"}


def name(g):
    return "" if "--no-names" in sys.argv else NAMES.get(g, "name_" + g)


os.makedirs("counts", exist_ok=True)
for i, s in enumerate(("S1", "S2", "S3")):
    with open("counts/%s.bed" % s, "w") as f:
        for c, p, st, g, reg, n in SITES:
            f.write("\t".join(map(str, (c, p - 1, p, "PAS", 0, st, g, name(g), reg, n[i]))) + "\n")
