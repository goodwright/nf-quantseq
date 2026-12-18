"""Writes data/genes.gtf (Ensembl-style, two genes without a gene_name) and
data/sites.bed (merged polyA clusters, BED6) for annotate_pas.R.

ENSG01 GENE1 (+, coding): site in its 3' UTR          -> UTR3, GENE1
ENSG02 no name (-, coding): site in its 3' UTR        -> UTR3, empty name
ENSG03 GENE3 (+, non-coding): site in the gene body   -> Gene, GENE3
ENSG04 no name (+, non-coding): site in the gene body -> Gene, empty name
no gene: site at 50,000                               -> intergenic, Intergenic
Expected annotation columns are in expected.tsv.
"""
import os

GENES = [  # id, name, strand, start, end, CDS (start, end) or None
    ("ENSG01", "GENE1", "+", 1000, 3000, (1000, 2000)),
    ("ENSG02", None, "-", 10000, 12000, (11000, 12000)),
    ("ENSG03", "GENE3", "+", 20000, 21000, None),
    ("ENSG04", None, "+", 30000, 31000, None),
]
os.makedirs("data", exist_ok=True)
with open("data/genes.gtf", "w") as f:
    for gid, name, st, a, b, cds in GENES:
        biotype = "protein_coding" if cds else "lncRNA"
        attr = 'gene_id "%s";' % gid + (' gene_name "%s";' % name if name else "") + ' gene_biotype "%s";' % biotype
        tattr = attr + ' transcript_id "%s";' % gid.replace("G", "T")
        rows = [("gene", a, b, attr), ("transcript", a, b, tattr), ("exon", a, b, tattr + ' exon_number "1";')]
        if cds:
            rows.append(("CDS", cds[0], cds[1], tattr + ' exon_number "1";'))
        for feat, s, e, at in rows:
            f.write("\t".join(map(str, ("1", "test", feat, s, e, ".", st, "0" if feat == "CDS" else ".", at))) + "\n")

SITES = [  # 1-based polyA site, strand, cluster name
    (2500, "+", "PAS_GENE1"),
    (10500, "-", "PAS_ENSG02"),
    (20500, "+", "PAS_GENE3"),
    (30500, "+", "PAS_ENSG04"),
    (50000, "+", "PAS_NOGENE"),
]
with open("data/sites.bed", "w") as f:
    for pos, st, name in SITES:
        f.write("1\t%d\t%d\t%s\t10\t%s\n" % (pos - 1, pos, name, st))
