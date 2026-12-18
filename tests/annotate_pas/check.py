"""Checks annotate_pas.R output (data/sites.annotated.bed, 9 columns, no header)
against expected.tsv: every site once, gene_id, gene_name and region as expected,
and exactly 9 tab-separated fields per line (an empty gene_name stays a field)."""
import csv

with open("expected.tsv") as f:
    expected = {r["name"]: (r["gene_id"], r["gene_name"], r["region"]) for r in csv.DictReader(f, delimiter="\t")}
got = {}
with open("data/sites.annotated.bed") as f:
    for line in f:
        x = line.rstrip("\n").split("\t")
        assert len(x) == 9, x
        assert x[3] not in got, x
        got[x[3]] = (x[6], x[7], x[8])
for name in sorted(expected):
    print(name, got.get(name), "expected", expected[name])
assert got == expected
print("annotate_pas.R gene names OK:", len(got), "sites")
