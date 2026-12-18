"""Checks apa_quantify.R output for counts written with make_counts.py --no-names:
gene_name must be an empty field on every row of every table (fread has to keep
the all-empty column as character; read as logical it would be written NA).

usage: check_no_names.py <prefix>
"""
import sys

prefix = sys.argv[1]
for suffix in ("pas_counts", "pas_cpm", "pas_usage", "gene_apa"):
    with open(prefix + "." + suffix + ".tsv") as f:
        head = f.readline().rstrip("\n").split("\t")
        gn = head.index("gene_name")
        n = 0
        for line in f:
            x = line.rstrip("\n").split("\t")
            assert len(x) == len(head) and x[gn] == "", (suffix, x)
            n += 1
        assert n > 0, suffix
    print(suffix, ": gene_name empty on", n, "rows")
