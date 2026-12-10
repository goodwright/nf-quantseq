"""Checks apa_quantify.R output: the top-2 distal usage columns against an
independent computation, and (with --base) that every column the base branch's
script writes is unchanged.

usage: check_top2.py <new prefix> [--base <base prefix>] (--min_pas_reads 10 --min_gene_reads 10 --utr3_only)
"""
import csv
import sys

MIN_PAS, MIN_GENE = 10, 10
new = sys.argv[1]
base = sys.argv[sys.argv.index("--base") + 1] if "--base" in sys.argv else None


def table(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


counts = table(new + ".pas_counts.tsv")
samples = [k for k in counts[0] if k.startswith("S")]
genes = {}
for r in counts:
    if r["region"] != "UTR3" or r["gene_id"] == "intergenic":
        continue
    tot = sum(int(r[s]) for s in samples)
    if tot >= MIN_PAS:
        genes.setdefault(r["gene_id"], []).append(r)

expected = {}
for g, sites in genes.items():
    if len(sites) < 2:
        continue
    plus = sites[0]["strand"] == "+"
    along = lambda r: int(r["pas_pos"]) if plus else -int(r["pas_pos"])   # 5'->3'
    top = sorted(sites, key=lambda r: (sum(int(r[s]) for s in samples), along(r)), reverse=True)[:2]
    prox, dist = sorted(top, key=along)
    for s in samples:
        p, d = int(prox[s]), int(dist[s])
        expected[(g, s)] = (prox["pas_pos"], dist["pas_pos"], p, d, d / (p + d) if p + d >= MIN_GENE and p + d > 0 else None)

got = table(new + ".gene_apa.tsv")
assert {(r["gene_id"], r["sample"]) for r in got} == set(expected), "gene x sample rows differ"
for r in got:
    e = expected[(r["gene_id"], r["sample"])]
    g = (r["top2_proximal_pos"], r["top2_distal_pos"], int(r["top2_proximal_reads"]), int(r["top2_distal_reads"]),
         None if r["top2_distal_usage"] == "NA" else float(r["top2_distal_usage"]))
    assert g[:4] == e[:4], (r["gene_id"], r["sample"], g, e)
    assert (g[4] is None) == (e[4] is None) and (g[4] is None or abs(g[4] - e[4]) < 1e-9), (r["gene_id"], r["sample"], g, e)
# spot checks of the designed cases
row = {(r["gene_id"], r["sample"]): r for r in got}
assert (row[("G1", "S1")]["top2_proximal_pos"], row[("G1", "S1")]["top2_distal_pos"]) == ("1500", "2000")
assert (row[("G2", "S1")]["top2_proximal_pos"], row[("G2", "S1")]["top2_distal_pos"]) == ("9900", "9500")
assert row[("G3", "S3")]["top2_distal_usage"] == "NA"
assert (row[("G4", "S1")]["top2_proximal_pos"], row[("G4", "S1")]["top2_distal_pos"]) == ("5400", "5800")

summary = table(new + ".apa_summary.tsv")
for r in summary:
    vals = sorted(e[4] for (g, s), e in expected.items() if s == r["sample"] and e[4] is not None)
    n = len(vals)
    med = (vals[(n - 1) // 2] + vals[n // 2]) / 2
    assert abs(float(r["median_top2_distal_usage"]) - med) < 1e-9, (r, med)
    assert int(r["genes_top2_quantified"]) == n, r

if base:
    for suffix in ("pas_counts", "pas_cpm", "pas_usage", "gene_apa", "apa_summary"):
        b, n = table(base + "." + suffix + ".tsv"), table(new + "." + suffix + ".tsv")
        assert len(b) == len(n), suffix
        for rb, rn in zip(b, n):
            assert all(rn[k] == v for k, v in rb.items()), (suffix, rb, rn)
    print("base columns unchanged")
print("top-2 distal usage OK:", len(got), "gene x sample rows")
