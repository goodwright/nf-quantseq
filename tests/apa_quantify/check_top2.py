"""Checks apa_quantify.R output: the top-2 distal usage columns and the weighted
mean position against an independent computation, and (with --base) that every
column the base branch's script writes is unchanged, except where the base
script's integer overflow gave NA for weighted_mean_pos_nt / relative_mean_pos.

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
wmean = {}
for g, sites in genes.items():
    if len(sites) < 2:
        continue
    plus = sites[0]["strand"] == "+"
    along = lambda r: int(r["pas_pos"]) if plus else -int(r["pas_pos"])   # 5'->3'
    top = sorted(sites, key=lambda r: (sum(int(r[s]) for s in samples), along(r)), reverse=True)[:2]
    prox, dist = sorted(top, key=along)
    first = min(sites, key=along)
    span = max(abs(int(r["pas_pos"]) - int(first["pas_pos"])) for r in sites)
    for s in samples:
        tot = sum(int(r[s]) for r in sites)
        w = sum(int(r[s]) * abs(int(r["pas_pos"]) - int(first["pas_pos"])) for r in sites) / tot if tot >= MIN_GENE else None
        wmean[(g, s)] = (w, w / span if w is not None and span > 0 else None)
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
def num(x):
    return None if x == "NA" else float(x)


for r in got:
    for col, e in zip(("weighted_mean_pos_nt", "relative_mean_pos"), wmean[(r["gene_id"], r["sample"])]):
        v = num(r[col])
        assert (v is None) == (e is None) and (v is None or abs(v - e) <= 1e-9 * max(1, abs(e))), (r["gene_id"], r["sample"], col, v, e)
# spot checks of the designed cases
row = {(r["gene_id"], r["sample"]): r for r in got}
assert (row[("G1", "S1")]["top2_proximal_pos"], row[("G1", "S1")]["top2_distal_pos"]) == ("1500", "2000")
assert (row[("G2", "S1")]["top2_proximal_pos"], row[("G2", "S1")]["top2_distal_pos"]) == ("9900", "9500")
assert row[("G3", "S3")]["top2_distal_usage"] == "NA"
assert (row[("G4", "S1")]["top2_proximal_pos"], row[("G4", "S1")]["top2_distal_pos"]) == ("5400", "5800")
assert abs(float(row[("G5", "S1")]["weighted_mean_pos_nt"]) - 2000) < 1e-9   # 1e6 x 3000 / 1.5e6

summary = table(new + ".apa_summary.tsv")
for r in summary:
    vals = sorted(e[4] for (g, s), e in expected.items() if s == r["sample"] and e[4] is not None)
    n = len(vals)
    med = (vals[(n - 1) // 2] + vals[n // 2]) / 2
    assert abs(float(r["median_top2_distal_usage"]) - med) < 1e-9, (r, med)
    assert int(r["genes_top2_quantified"]) == n, r

if base:
    overflowed = 0
    for suffix in ("pas_counts", "pas_cpm", "pas_usage", "gene_apa", "apa_summary"):
        b, n = table(base + "." + suffix + ".tsv"), table(new + "." + suffix + ".tsv")
        assert len(b) == len(n), suffix
        for rb, rn in zip(b, n):
            for k, v in rb.items():
                if suffix == "gene_apa" and k in ("weighted_mean_pos_nt", "relative_mean_pos") and v == "NA" and rn[k] != "NA":
                    overflowed += 1   # the base script's overflow; the new value is checked above
                    continue
                assert rn[k] == v, (suffix, k, rb, rn)
    # G5 S1 and S2, two columns each, against a base from before the overflow fix (3426f12);
    # none against a base that has it (main since PR 15)
    assert overflowed in (0, 4), overflowed
    print("base columns unchanged, except", overflowed, "overflow NAs now filled")
# Gene names, read raw (csv would also read a quoted "" as empty): G6 has no name and
# must be written as an empty field, not "" or NA; the intergenic site keeps "Intergenic"
for suffix in ("pas_counts", "pas_cpm", "pas_usage", "gene_apa"):
    with open(new + "." + suffix + ".tsv") as f:
        head = f.readline().rstrip("\n").split("\t")
        gi, gn = head.index("gene_id"), head.index("gene_name")
        seen = set()
        for line in f:
            x = line.rstrip("\n").split("\t")
            assert len(x) == len(head), (suffix, x)
            want = {"G6": "", "intergenic": "Intergenic"}.get(x[gi], "name_" + x[gi])
            assert x[gn] == want, (suffix, x)
            seen.add(x[gi])
        assert "G6" in seen, suffix
        assert ("intergenic" in seen) == (suffix in ("pas_counts", "pas_cpm")), suffix
print("gene names OK: G6 empty, intergenic named Intergenic")
print("top-2 distal usage OK:", len(got), "gene x sample rows")
