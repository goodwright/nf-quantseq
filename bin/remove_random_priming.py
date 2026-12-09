#!/usr/bin/env python3
"""Remove internal-priming artefacts from QuantSeq polyA site calls.

Python port of remove_random_priming.R (A. M. Chakrabarti, 2018). It writes the
same two BED files, byte for byte, as that script did with --fasta, and draws the
same three QC plots with matplotlib:

  <out>.artefactsannotated.bed  every site with reads >= --minreads: 0-based start,
                                121 nt window sequence, A content, A-content bin, PAS
  <out>.filteredunique.bed      sites passing the A-content thresholds, clustered
                                within --clusterdist, one site (max reads, then most
                                3') per cluster, named <cluster>_<PAS>_<A content>
  <out>.a_content_distribution.pdf, <out>.a_content_by_pas.pdf, <out>.qc.pdf

Steps, as in the R script:
1. Read the + and - strand bedGraphs of read 3' ends; keep the standard
   chromosomes of each file (GenomeInfoDb::keepStandardChromosomes, whose naming
   tables are embedded below); keep sites with score >= --minreads.
2. Take the 121 nt window centred on the site's 3' end from the genome FASTA
   (reverse complement on the - strand); drop sites whose window runs off the
   chromosome.
3. A content = fraction of A in window positions 61-80 (the 20 nt downstream).
4. PAS = AATAAA, else ATTAAA, else any of 16 alternative hexamers (Herzog et al.),
   else None, searched in window positions 20-60.
5. Keep sites with A content below --pas (AATAAA/ATTAAA), --apa (APA) or --nopas
   (None); merge sites on the same strand closer than --clusterdist; keep the site
   with most reads in each cluster, the 3'-most one on ties.

   With --cluster_method nms (not in the R script) step 5 instead keeps sites by
   non-maximum suppression: the site with most reads (3'-most on ties) is kept and
   sites closer than --clusterdist to it are dropped, repeatedly. The default merge
   chains: sites each under --clusterdist from the next join one cluster however
   long it gets, so a dense 3' region keeps one site. NMS drops a site only next
   to a stronger one, and filteredunique.bed names are then numbered per site.
"""
import argparse
import bisect
import os
import re
import sys


# GenomeInfoDb 1.30.1 genomeStyles(): (species, [(style, seqnames), ...]) in R's order.
# NA entries are left out; they never match a sequence name.
SEQNAME_STYLES = [
    ('Arabidopsis_thaliana', [
        ('NCBI', ('1', '2', '3', '4', '5', 'MT', 'Pltd')),
        ('TAIR9', ('Chr1', 'Chr2', 'Chr3', 'Chr4', 'Chr5', 'ChrM', 'ChrC')),
        ('Ensembl', ('1', '2', '3', '4', '5', 'Mt', 'Pt')),
    ]),
    ('Caenorhabditis_elegans', [
        ('NCBI', ('I', 'II', 'III', 'IV', 'V', 'X', 'MT')),
        ('UCSC', ('chrI', 'chrII', 'chrIII', 'chrIV', 'chrV', 'chrX', 'chrM')),
        ('Ensembl', ('I', 'II', 'III', 'IV', 'V', 'X', 'MtDNA')),
    ]),
    ('Canis_familiaris', [
        ('NCBI', ('1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18',
            '19', '20', '21', '22', '23', '24', '25', '26', '27', '28', '29', '30', '31', '32', '33', '34',
            '35', '36', '37', '38', 'X', 'Y', 'MT')),
        ('UCSC', ('chr1', 'chr2', 'chr3', 'chr4', 'chr5', 'chr6', 'chr7', 'chr8', 'chr9', 'chr10', 'chr11', 'chr12',
            'chr13', 'chr14', 'chr15', 'chr16', 'chr17', 'chr18', 'chr19', 'chr20', 'chr21', 'chr22', 'chr23',
            'chr24', 'chr25', 'chr26', 'chr27', 'chr28', 'chr29', 'chr30', 'chr31', 'chr32', 'chr33', 'chr34',
            'chr35', 'chr36', 'chr37', 'chr38', 'chrX', 'chrY', 'chrM')),
        ('Ensembl', ('1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18',
            '19', '20', '21', '22', '23', '24', '25', '26', '27', '28', '29', '30', '31', '32', '33', '34',
            '35', '36', '37', '38', 'X', 'MT')),
    ]),
    ('Cyanidioschyzon_merolae', [
        ('NCBI', ('1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18',
            '19', '20', 'MT', 'Pltd')),
        ('ASM9120v1', ('Chr1', 'Chr2', 'Chr3', 'Chr4', 'Chr5', 'Chr6', 'Chr7', 'Chr8', 'Chr9', 'Chr10', 'Chr11', 'Chr12',
            'Chr13', 'Chr14', 'Chr15', 'Chr16', 'Chr17', 'Chr18', 'Chr19', 'Chr20', 'Mito', 'Chloro')),
        ('Ensembl', ('1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18',
            '19', '20', 'Mito', 'Chloro')),
    ]),
    ('Drosophila_melanogaster', [
        ('NCBI', ('2L', '2R', '3L', '3R', '4', 'X', 'Y', 'MT', '2LHet', '2Rhet', '3LHet', '3RHet', 'Xhet', 'Yhet',
            'Un')),
        ('UCSC', ('chr2L', 'chr2R', 'chr3L', 'chr3R', 'chr4', 'chrX', 'chrY', 'chrM', 'chr2LHet', 'chr2RHet',
            'chr3LHet', 'chr3RHet', 'chrXHet', 'chrYHet', 'chrU', 'chrUextra')),
        ('Ensembl', ('2L', '2R', '3L', '3R', '4', 'X', 'Y', 'dmel_mitochondrion_genome', '2LHet', '2RHet', '3LHet',
            '3RHet', 'XHet', 'YHet', 'U', 'Uextra')),
    ]),
    ('Homo_sapiens', [
        ('NCBI', ('1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18',
            '19', '20', '21', '22', 'X', 'Y', 'MT')),
        ('UCSC', ('chr1', 'chr2', 'chr3', 'chr4', 'chr5', 'chr6', 'chr7', 'chr8', 'chr9', 'chr10', 'chr11', 'chr12',
            'chr13', 'chr14', 'chr15', 'chr16', 'chr17', 'chr18', 'chr19', 'chr20', 'chr21', 'chr22', 'chrX',
            'chrY', 'chrM')),
        ('dbSNP', ('ch1', 'ch2', 'ch3', 'ch4', 'ch5', 'ch6', 'ch7', 'ch8', 'ch9', 'ch10', 'ch11', 'ch12', 'ch13',
            'ch14', 'ch15', 'ch16', 'ch17', 'ch18', 'ch19', 'ch20', 'ch21', 'ch22', 'chX', 'chY', 'chMT')),
        ('Ensembl', ('1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18',
            '19', '20', '21', '22', 'X', 'Y', 'MT')),
    ]),
    ('Mus_musculus', [
        ('NCBI', ('1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18',
            '19', 'X', 'Y', 'MT')),
        ('UCSC', ('chr1', 'chr2', 'chr3', 'chr4', 'chr5', 'chr6', 'chr7', 'chr8', 'chr9', 'chr10', 'chr11', 'chr12',
            'chr13', 'chr14', 'chr15', 'chr16', 'chr17', 'chr18', 'chr19', 'chrX', 'chrY', 'chrM')),
        ('Ensembl', ('1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18',
            '19', 'X', 'Y', 'MT')),
    ]),
    ('Oryza_sativa', [
        ('NCBI', ('1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', 'MT', 'Pltd')),
        ('MSU6', ('1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', 'Mt', 'Pt', 'Sy', 'Un')),
        ('Ensembl', ('1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12')),
    ]),
    ('Populus_trichocarpa', [
        ('NCBI', ('LGI', 'LGII', 'LGIII', 'LGIV', 'LGV', 'LGVI', 'LGVII', 'LGVIII', 'LGIX', 'LGX', 'LGXI', 'LGXII',
            'LGXIII', 'LGIV', 'LGXV', 'LGVI', 'LGVII', 'LGVIII', 'LGXIX', 'Pltd')),
        ('JGI2.F', ('T', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18',
            '19')),
        ('Ensembl', ('1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18',
            '19')),
    ]),
    ('Rattus_norvegicus', [
        ('NCBI', ('1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18',
            '19', '20', 'X', 'Y', 'MT')),
        ('UCSC', ('chr1', 'chr2', 'chr3', 'chr4', 'chr5', 'chr6', 'chr7', 'chr8', 'chr9', 'chr10', 'chr11', 'chr12',
            'chr13', 'chr14', 'chr15', 'chr16', 'chr17', 'chr18', 'chr19', 'chr20', 'chrX', 'chrY', 'chrM')),
        ('Ensembl', ('1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18',
            '19', '20', 'X', 'Y', 'MT')),
    ]),
    ('Saccharomyces_cerevisiae', [
        ('NCBI', ('I', 'II', 'III', 'IV', 'V', 'VI', 'VII', 'VIII', 'IX', 'X', 'XI', 'XII', 'XIII', 'XIV', 'XV',
            'XVI', 'MT', '2uM')),
        ('UCSC', ('chrI', 'chrII', 'chrIII', 'chrIV', 'chrV', 'chrVI', 'chrVII', 'chrVIII', 'chrIX', 'chrX', 'chrXI',
            'chrXII', 'chrXIII', 'chrXIV', 'chrXV', 'chrXVI', 'chrM', '2micron')),
        ('Ensembl', ('I', 'II', 'III', 'IV', 'V', 'VI', 'VII', 'VIII', 'IX', 'X', 'XI', 'XII', 'XIII', 'XIV', 'XV',
            'XVI', 'Mito')),
    ]),
    ('Zea_mays', [
        ('NCBI', ('1', '2', '3', '4', '5', '6', '7', '8', '9', '10', 'MT', 'Pltd')),
        ('AGPvF', ('1', '2', '3', '4', '5', '6', '7', '8', '9', '10', 'mitochondrion', 'chloroplast')),
        ('Ensembl', ('1', '2', '3', '4', '5', '6', '7', '8', '9', '10', 'Mt', 'Pt')),
    ]),
]

APA_MOTIFS = ("TATAAA", "AGTAAA", "AATACA", "CATAAA", "AATATA", "GATAAA", "AATGAA", "AAGAAA",
              "ACTAAA", "AATAGA", "AATAAT", "AACAAA", "ATTACA", "ATTATA", "AACAAG", "AATAAG")
PAS_LEVELS = ("AATAAA", "ATTAAA", "APA", "None")

# Biostrings DNA alphabet and its complement (reverseComplement on a DNAString)
DNA_ALPHABET = b"ACGTMRWSYKVHDBN-+."
COMPLEMENT = bytes.maketrans(DNA_ALPHABET, b"TGCAKYWSRMBDHVN-+.")
NOT_DNA = bytes(c for c in range(256) if c not in DNA_ALPHABET)

# cut(A_content, breaks = seq(0, 1, 0.1), include.lowest = TRUE): R's seq() gives
# from + (0:n) * by, with the last value capped at 'to'
BREAKS = [i * 0.1 for i in range(11)]
BREAKS[-1] = min(BREAKS[-1], 1.0)


# ==========
# GenomeInfoDb 1.30.1 rankSeqlevels(): the "natural" chromosome order that
# GenomicRanges::makeGRangesFromDataFrame() gives the seqlevels of the ranges it
# builds. The R script numbers its PAS clusters in this order.
# ==========

ROMAN_VALUES = {"I": 1, "V": 5, "X": 10, "L": 50, "C": 100, "D": 500, "M": 1000}


def _roman2numeric(x):
    """utils:::.roman2numeric for one string; None for NA."""
    if not x:
        return None
    y = x.upper()
    for a, b in (("CM", "DCCCC"), ("CD", "CCCC"), ("XC", "LXXXX"), ("XL", "XXXX"), ("IX", "VIIII"), ("IV", "IIII")):
        y = y.replace(a, b)
    if not re.fullmatch(r"M{0,3}D?C{0,4}L?X{0,4}V?I{0,4}", y):
        return None
    return sum(ROMAN_VALUES[c] for c in y)


def _is_roman(x):
    return _roman2numeric(x) is not None and x.upper() == x


def _nb_part(x):
    return re.match(r"[0-9]*", x).group(0)


def _is_short_nb(x, abc=""):
    return re.fullmatch("[1-9][0-9]*" + abc, x, re.DOTALL) is not None and len(_nb_part(x)) <= 6


def _factor_codes(values):
    """as.integer(factor(values)) in the C locale"""
    levels = sorted(set(values))
    code = {v: i + 1 for i, v in enumerate(levels)}
    return [code[v] for v in values]


def rank_seqlevels(seqnames):
    """Rank (1-based) of each name in seqnames, as GenomeInfoDb:::rankSeqlevels(seqnames)."""
    seqlevels = sorted(set(seqnames))
    prov = [None] * len(seqlevels)
    last = [0]

    def assign(idx, ints=None):
        if ints is None:
            ints = [0] * len(idx)
        lo = min(ints)
        new = [last[0] + v - lo + 1 for v in ints]
        for i, v in zip(idx, new):
            prov[i] = v
        last[0] = max(new)

    def supergroup(prefix):
        sgidx = [i for i, s in enumerate(seqlevels) if prov[i] is None and s[:len(prefix)] == prefix]
        if not sgidx:
            return
        suf = [seqlevels[i][len(prefix):] for i in sgidx]
        n = len(suf)
        is_nb = [_is_short_nb(x) for x in suf]
        sfx = {c: [_is_short_nb(x, c) for x in suf] for c in "AaBbLR"}
        is_nbws = [is_nb[k] or any(sfx[c][k] for c in "AaBbLR") for k in range(n)]
        is_nbxxx = [_is_short_nb(x, ".*") and not is_nbws[k] for k, x in enumerate(suf)]
        is_W = [x == "W" for x in suf]
        is_Z = [x == "Z" for x in suf]
        is_X = [x == "X" for x in suf]
        is_Y = [x == "Y" for x in suf]
        x_sexual = (any(is_Y) or any(is_nbws) or any(is_nbxxx)) if any(is_X) else True
        is_sex = [v and x_sexual for v in is_X]
        is_roman = [_is_roman(x) and not is_sex[k] for k, x in enumerate(suf)]
        is_U = [x == "U" for x in suf]
        is_MT = [x == "MT" for x in suf]
        is_M = [x == "M" for x in suf]
        pre = lambda p: [x[:len(p)] == p for x in suf]
        is_Wxxx = [a and not is_W[k] and not is_roman[k] for k, a in enumerate(pre("W"))]
        is_Zxxx = [a and not is_Z[k] and not is_roman[k] for k, a in enumerate(pre("Z"))]
        is_Xxxx = [a and not is_X[k] and not is_roman[k] for k, a in enumerate(pre("X"))]
        is_Yxxx = [a and not is_Y[k] and not is_roman[k] for k, a in enumerate(pre("Y"))]
        is_Uxxx = [a and not is_U[k] and not is_roman[k] for k, a in enumerate(pre("U"))]
        is_MTxxx = [a and not is_MT[k] and not is_roman[k] for k, a in enumerate(pre("MT"))]
        is_Mxxx = [a and not is_M[k] and not is_MT[k] and not is_MTxxx[k] and not is_roman[k]
                   for k, a in enumerate(pre("M"))]
        is_xxx = [not (is_roman[k] or is_nbws[k] or is_W[k] or is_Z[k] or is_sex[k] or is_Y[k] or is_U[k]
                       or is_M[k] or is_MT[k] or is_nbxxx[k] or is_Wxxx[k] or is_Zxxx[k] or is_Xxxx[k]
                       or is_Yxxx[k] or is_Uxxx[k] or is_Mxxx[k] or is_MTxxx[k]) for k in range(n)]
        sel = lambda mask: [k for k in range(n) if mask[k]]

        k = sel(is_roman)
        if k:
            assign([sgidx[j] for j in k], [_roman2numeric(suf[j]) for j in k])
        k = sel(is_nbws)
        if k:
            ints = []
            for j in k:
                x = suf[j]
                if is_nb[j]:
                    ints.append(7 * int(x))
                else:
                    for off, c in enumerate("AaBbLR", start=1):
                        if sfx[c][j]:
                            ints.append(7 * int(x[:-1]) + off)
                            break
            assign([sgidx[j] for j in k], ints)
        for mask in (is_W, is_Z, is_sex, is_Y, is_U, is_M, is_MT):
            k = sel(mask)
            if k:
                assign([sgidx[j] for j in k])
        k = sel(is_nbxxx)
        if k:
            ints1 = [int(_nb_part(suf[j])) for j in k]
            ints2 = _factor_codes([suf[j][len(_nb_part(suf[j])):] for j in k])
            m = max(ints2) + 1
            assign([sgidx[j] for j in k], [m * a + b for a, b in zip(ints1, ints2)])
        for mask, drop in ((is_Wxxx, 1), (is_Zxxx, 1), (is_Xxxx, 1), (is_Yxxx, 1), (is_Uxxx, 1),
                           (is_Mxxx, 1), (is_MTxxx, 2)):
            k = sel(mask)
            if k:
                assign([sgidx[j] for j in k], _factor_codes([suf[j][drop:] for j in k]))
        k = sel(is_xxx)
        if k:
            assign([sgidx[j] for j in k], _factor_codes([suf[j] for j in k]))

    for prefix in ("CHR", "chr", "CH", "ch", ""):
        supergroup(prefix)
    order = sorted(range(len(seqlevels)), key=lambda i: prov[i])        # order(): stable
    level_rank = {seqlevels[i]: r + 1 for r, i in enumerate(order)}
    return [level_rank[s] for s in seqnames]


def msg(*parts):
    print(*parts, sep="", file=sys.stderr, flush=True)


def r_character(x):
    """as.character() / paste0() of a double: 15 significant digits."""
    return "%.15g" % x


BIN_LABELS = ["%s-%s" % (r_character(BREAKS[i]), r_character(BREAKS[i + 1])) for i in range(10)]


def fwrite_double(x):
    """data.table::fwrite of a double: shortest form, scientific when strictly shorter."""
    if x == int(x) and abs(x) < 1e15:
        fixed = str(int(x))
        digits = fixed.lstrip("-")
        if digits == "0":
            return "0"
        mant = digits.rstrip("0")
        sci = ("-" if x < 0 else "") + mant[0] + ("." + mant[1:] if len(mant) > 1 else "") + "e+%02d" % (len(digits) - 1)
        return sci if len(sci) < len(fixed) else fixed
    return "%.15g" % x


def bed_score(x):
    """rtracklayer::export.bed of a score: integers in full."""
    return str(int(x)) if x == int(x) else "%.15g" % x


def standard_chromosomes(levels):
    """GenomeInfoDb::standardChromosomes(x) with species = NULL (GenomeInfoDb 1.30.1)."""
    if not levels:
        return []
    present = set(levels)
    counts = [(style, sum(1 for z in names if z in present))
              for _, styles in SEQNAME_STYLES for style, names in styles]
    best = max(n for _, n in counts)
    if best == 0:
        return []                      # style not recognised: no standard chromosomes
    style = next(s for s, n in counts if n == best)
    standard = set()
    for _, styles in SEQNAME_STYLES:
        for s, names in styles:
            if s == style:
                standard.update(z for z in names if z in present)
    kept = [l for l in levels if l in standard]
    if not kept:
        sys.exit("cannot determine standard chromosomes; try specifying 'species' argument")
    return kept


def read_bedgraph(path, strand):
    """rtracklayer::import.bedGraph: 1-based start; seqlevels in order of appearance."""
    sites, levels, seen = [], [], set()
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("track", "browser", "#")):
                continue
            f = line.split()
            if f[0] not in seen:
                seen.add(f[0])
                levels.append(f[0])
            sites.append([f[0], int(f[1]) + 1, int(f[2]), float(f[3]), strand])
    standard = standard_chromosomes(levels)
    keep = set(standard)
    return [s for s in sites if s[0] in keep], standard


def read_fai(path):
    fai = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            fai[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))
    return fai


def build_fai(fasta, out):
    with open(fasta, "rb") as fh, open(out, "w") as fo:
        name, length, offset, lb, lw = None, 0, 0, 0, 0
        pos = 0
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    fo.write("%s\t%d\t%d\t%d\t%d\n" % (name, length, offset, lb, lw))
                name = line[1:].split()[0].decode()
                length, lb, lw = 0, 0, 0
                offset = pos + len(line)
            else:
                n = len(line.rstrip(b"\r\n"))
                if lb == 0:
                    lb, lw = n, len(line)
                length += n
            pos += len(line)
        if name is not None:
            fo.write("%s\t%d\t%d\t%d\t%d\n" % (name, length, offset, lb, lw))


def fetch(fh, entry, start, end):
    """Bases start..end (1-based, inclusive) of a FASTA record, upper case."""
    _, offset, lb, lw = entry
    s0, e0 = start - 1, end - 1
    a = offset + (s0 // lb) * lw + s0 % lb
    b = offset + (e0 // lb) * lw + e0 % lb + 1
    fh.seek(a)
    seq = fh.read(b - a).replace(b"\n", b"").replace(b"\r", b"").upper()
    if len(seq) != end - start + 1:
        sys.exit("FASTA read error at %d-%d" % (start, end))
    if seq.translate(None, NOT_DNA) != seq:
        sys.exit("Non-DNA character in FASTA at %d-%d" % (start, end))
    return seq


def pas_class(window):
    up = window[19:60]
    if "AATAAA" in up:
        return "AATAAA"
    if "ATTAAA" in up:
        return "ATTAAA"
    if any(m in up for m in APA_MOTIFS):
        return "APA"
    return "None"


def a_bin(x):
    """.bincode(x, breaks, right = TRUE, include.lowest = TRUE)"""
    if x == BREAKS[0]:
        return 0
    i = bisect.bisect_left(BREAKS, x) - 1
    if not 0 <= i < 10:
        sys.exit("A content %r outside [0, 1]" % x)
    return i


def pick_nms(by_group, clusterdist):
    """Non-maximum suppression within each (chromosome, strand) group.

    Take the site with most reads (the 3'-most one on ties: largest end on +,
    smallest start on -), drop every site that reduce(min.gapwidth = clusterdist)
    would merge with it (gap = other start - this end - 1 < clusterdist, either
    side), and repeat until no site is left. Kept sites are therefore never merged
    by reduce(), but unlike reduce() a run of sites spaced under clusterdist apart
    does not chain into one cluster: a site is dropped only next to a stronger one.
    For one-nucleotide sites this keeps sites more than clusterdist nt apart.

    by_group: {(chromosome rank, strand index): [row, ...]}. Returns {id(row): n}
    for the kept rows, numbered in reduce()'s order (group, then start).
    """
    number = {}
    n = 0
    for key in sorted(by_group):
        rows = sorted(by_group[key], key=lambda r: (r[1], r[2]))
        # bedgraph intervals of one strand do not overlap, so ends are sorted too
        starts = [r[1] for r in rows]
        ends = [r[2] for r in rows]
        if rows[0][4] == "+":
            order = sorted(range(len(rows)), key=lambda i: (-rows[i][3], -ends[i]))
        else:
            order = sorted(range(len(rows)), key=lambda i: (-rows[i][3], starts[i]))
        dead = bytearray(len(rows))
        keep = []
        for i in order:
            if dead[i]:
                continue
            keep.append(i)
            lo = bisect.bisect_left(ends, starts[i] - clusterdist)
            hi = bisect.bisect_right(starts, ends[i] + clusterdist)
            dead[lo:hi] = b"\x01" * (hi - lo)
        for i in sorted(keep):
            n += 1
            number[id(rows[i])] = n
    return number


def main():
    p = argparse.ArgumentParser(description="Remove internal priming from QuantSeq polyA sites")
    p.add_argument("--bg_pos", required=True, help="Positive strand bedgraph polyA ends")
    p.add_argument("--bg_neg", required=True, help="Negative strand bedgraph polyA ends")
    p.add_argument("--output", required=True, help="Output bed file")
    p.add_argument("--minreads", required=True, help="Minimum read count threshold")
    p.add_argument("--pas", required=True, help="Threshold for sites with canonical polyA signal")
    p.add_argument("--apa", required=True, help="Threshold for sites with alternative polyA signal")
    p.add_argument("--nopas", required=True, help="Threshold for sites with no polyA signal")
    p.add_argument("--clusterdist", required=True, help="Distance within which to cluster pA sites")
    p.add_argument("--fasta", required=True, help="Genome FASTA the reads were aligned to (uncompressed)")
    p.add_argument("--fasta_fai", help="samtools faidx index of --fasta (built if not given)")
    p.add_argument("--cores", help="Ignored; kept for compatibility with the R script")
    p.add_argument("--org", help="Ignored; window sequences come from --fasta")
    p.add_argument("--no_plots", action="store_true", help="Skip the PDF plots")
    p.add_argument("--cluster_method", choices=("reduce", "nms"), default="reduce",
                   help="reduce: single-linkage merge of sites closer than --clusterdist, one site "
                        "per cluster (the R script's behaviour); nms: non-maximum suppression, keep "
                        "the site with most reads, drop sites within --clusterdist of it, repeat")
    opt = p.parse_args()

    minreads = int(float(opt.minreads))
    clusterdist = int(float(opt.clusterdist))
    thr = {"pas": float(opt.pas), "apa": float(opt.apa), "nopas": float(opt.nopas)}

    # ==========
    # Sites from both strands, standard chromosomes, min reads
    # ==========
    pos, pos_levels = read_bedgraph(opt.bg_pos, "+")
    neg, neg_levels = read_bedgraph(opt.bg_neg, "-")
    levels = pos_levels + [l for l in neg_levels if l not in set(pos_levels)]   # c(): union, x first
    rank = {l: i for i, l in enumerate(levels)}
    bg = pos + neg
    bg.sort(key=lambda s: (rank[s[0]], 0 if s[4] == "+" else 1, s[1], s[2]))     # sort(GRanges)
    sites = [s for s in bg if s[3] >= minreads]
    msg(len(sites), " out of ", len(bg), " remaining")

    # ==========
    # 121 nt window centred on the 3' end of each site
    # ==========
    msg("Getting 120 nt window sequence")
    if opt.fasta.endswith(".gz"):
        sys.exit("--fasta must be uncompressed")
    fai_path = opt.fasta_fai or opt.fasta + ".fai"
    if not os.path.exists(fai_path):
        build_fai(opt.fasta, fai_path)
    fai = read_fai(fai_path)
    sites = [s for s in sites if s[0] in fai]
    kept, dropped = [], 0
    for s in sites:
        centre = s[2] if s[4] == "+" else s[1]
        w0, w1 = centre - 60, centre + 60
        if w0 >= 1 and w1 <= fai[s[0]][0]:
            kept.append(s + [w0, w1])
        else:
            dropped += 1
    if dropped:
        msg(dropped, " sites dropped: 121 nt window outside the chromosome")
    sites = kept
    with open(opt.fasta, "rb") as fh:
        for s in sites:
            seq = fetch(fh, fai[s[0]], s[5], s[6])
            if s[4] == "-":
                seq = seq.translate(COMPLEMENT)[::-1]
            s.append(seq.decode())

    # ==========
    # A content downstream, PAS upstream
    # ==========
    msg("Examining A content")
    msg("Examining PAS presence")
    rows = []
    for chrom, start, end, score, strand, _, _, seq in sites:
        down = seq[60:80]
        a = down.count("A") / len(down)
        rows.append((chrom, start, end, score, strand, seq, a, a_bin(a), pas_class(seq)))

    if not opt.no_plots:
        msg("Plotting nucleotide composition")
        make_plots(rows, opt.output)

    # ==========
    # All sites with their annotation (0-based BED coordinates)
    # ==========
    with open(re.sub("bed$", "artefactsannotated.bed", opt.output), "w") as fo:
        for chrom, start, end, score, strand, seq, a, b, pas in rows:
            fo.write("\t".join((chrom, str(start - 1), str(end), ".", fwrite_double(score), strand,
                                seq, fwrite_double(a), BIN_LABELS[b], pas)) + "\n")

    # ==========
    # Filter on A content, cluster, one site per cluster
    # ==========
    msg("Filtering BED")
    limit = {"AATAAA": thr["pas"], "ATTAAA": thr["pas"], "APA": thr["apa"], "None": thr["nopas"]}
    filtered = [r for r in rows if r[8] in ("AATAAA", "ATTAAA") and r[6] < limit[r[8]]] + \
               [r for r in rows if r[8] == "APA" and r[6] < limit["APA"]] + \
               [r for r in rows if r[8] == "None" and r[6] < limit["None"]]
    filtered.sort(key=lambda r: (rank[r[0]], r[1]))                             # setorder(seqnames, start)
    msg("Input clusters: ", len(rows))
    msg("Output clusters after filtering: ", len(filtered))

    # reduce(min.gapwidth = clusterdist): per chromosome and strand, ranges whose gap
    # (next start - current end - 1) is below min.gapwidth are merged. Clusters are
    # numbered in reduce()'s order: chromosome, strand (+ then -), start, where the
    # chromosome order is rankSeqlevels() of the seqlevels, as GRanges(<data.table>)
    # re-sorts them.
    natural = dict(zip(levels, rank_seqlevels(levels)))
    by_group = {}
    for r in filtered:
        by_group.setdefault((natural[r[0]], 0 if r[4] == "+" else 1), []).append(r)
    if opt.cluster_method == "nms":
        cluster_of = pick_nms(by_group, clusterdist)
        chosen = set(cluster_of)
        msg("Sites kept by non-maximum suppression: ", len(chosen))
    else:
        cluster_of = {}
        n_clusters = 0
        for key in sorted(by_group):
            cur_end = None
            for r in sorted(by_group[key], key=lambda r: (r[1], r[2])):
                if cur_end is None or r[1] - cur_end - 1 >= clusterdist:
                    n_clusters += 1
                    cur_end = r[2]
                else:
                    cur_end = max(cur_end, r[2])
                cluster_of[id(r)] = n_clusters

        best = {}
        for r in filtered:
            c = cluster_of[id(r)]
            b = best.get(c)
            if b is None or r[3] > b[3] or (r[3] == b[3] and (r[2] > b[2] if r[4] == "+" else r[1] < b[1])):
                best[c] = r
        chosen = set(id(r) for r in best.values())
    unique = [r for r in filtered if r[4] == "+" and id(r) in chosen] + \
             [r for r in filtered if r[4] == "-" and id(r) in chosen]
    with open(re.sub("bed$", "filteredunique.bed", opt.output), "w") as fo:
        for r in unique:
            chrom, start, end, score, strand, seq, a, b, pas = r
            name = "PAS%d_%s_%s" % (cluster_of[id(r)], pas, r_character(a))
            fo.write("\t".join((chrom, str(start - 1), str(end), name, bed_score(score), strand)) + "\n")

    msg("Completed")


def make_plots(rows, output):
    """The R script's three QC plots, drawn with matplotlib."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    a = np.array([r[6] for r in rows], dtype=float)
    pas = np.array([r[8] for r in rows])
    bins = np.array([r[7] for r in rows])
    mm = 1 / 25.4

    def nrd0(x):
        """stats::bw.nrd0, ggplot2's default density bandwidth"""
        if len(x) < 2:
            return 1.0
        hi = np.std(x, ddof=1)
        q75, q25 = np.percentile(x, [75, 25])
        lo = min(hi, (q75 - q25) / 1.34) or hi or abs(x[0]) or 1.0
        return 0.9 * lo * len(x) ** -0.2

    def density(x, grid, bw):
        vals, counts = np.unique(x, return_counts=True)
        z = (grid[:, None] - vals[None, :]) / bw
        return (np.exp(-0.5 * z * z) * counts).sum(axis=1) / (len(x) * bw * np.sqrt(2 * np.pi))

    # 1. A content distribution
    fig, ax = plt.subplots(figsize=(210 * mm, 148 * mm))
    if len(a):
        grid = np.linspace(a.min(), a.max(), 512)
        ax.plot(grid, density(a, grid, nrd0(a)), color="black")
    ax.set_xlabel("A content 20 nt downstream of pA site")
    ax.set_ylabel("Density")
    fig.tight_layout()
    fig.savefig(re.sub("bed$", "a_content_distribution.pdf", output))
    plt.close(fig)

    # 2. A content by PAS class (violin, adjust = 2; boxplot without outliers; n)
    colours = dict(zip(sorted(PAS_LEVELS), ("#4E79A7", "#F28E2B", "#E15759", "#76B7B2")))
    fig, ax = plt.subplots(figsize=(210 * mm, 148 * mm))
    for i, k in enumerate(PAS_LEVELS, start=1):
        x = a[pas == k]
        if len(x) == 0:
            continue
        if len(np.unique(x)) > 1:
            grid = np.linspace(x.min(), x.max(), 512)
            d = density(x, grid, 2 * nrd0(x))
            d = d / d.max() * 0.45
            ax.fill_betweenx(grid, i - d, i + d, facecolor="none", edgecolor=colours[k])
        ax.boxplot(x, positions=[i], widths=0.1, showfliers=False,
                   boxprops={"color": colours[k]}, whiskerprops={"color": colours[k]},
                   capprops={"color": colours[k]}, medianprops={"color": colours[k]})
        ax.text(i - 0.15, 1, str(len(x)), ha="right", va="center")
    ax.set_xticks(range(1, 5))
    ax.set_xticklabels(PAS_LEVELS)
    ax.set_xlim(0.4, 4.6)
    ax.set_xlabel("poly A signal")
    ax.set_ylabel("A content")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(re.sub("bed$", "a_content_by_pas.pdf", output))
    plt.close(fig)

    # 3. Nucleotide composition around the site, by A-content bin (rows) and PAS (columns)
    seqs = np.frombuffer("".join(r[5] for r in rows).encode(), dtype=np.uint8).reshape(-1, 121) \
        if rows else np.zeros((0, 121), dtype=np.uint8)
    present = sorted(set(bins.tolist()))
    pos = np.arange(1, 122) - 60
    nuc_colours = (("A", "green"), ("C", "blue"), ("G", "orange"), ("T", "red"))
    fig, axes = plt.subplots(max(len(present), 1), 4, figsize=(11.69 * 1.75, 8.27 * 1.75),
                             sharex=True, sharey=True, squeeze=False)
    for i, b in enumerate(present):
        for j, k in enumerate(PAS_LEVELS):
            ax = axes[i, j]
            ax.axvspan(0, 20, color="grey", alpha=0.25, lw=0)
            sel = seqs[(bins == b) & (pas == k)]
            if len(sel):
                for base, col in nuc_colours:
                    ax.plot(pos, (sel == ord(base)).mean(axis=0), color=col, lw=1, label=base)
                ax.text(0.98, 0.95, "n = %d" % len(sel), transform=ax.transAxes, ha="right", va="top", fontsize=8)
            if i == 0:
                ax.set_title(k)
            if j == 3:
                ax.yaxis.set_label_position("right")
                ax.set_ylabel(BIN_LABELS[b], rotation=270, labelpad=12)
            ax.set_xticks(range(-60, 61, 15))
    for ax in axes[-1]:
        ax.set_xlabel("Nucleotide position")
    axes[0, 0].yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0))
    handles = [plt.Line2D([], [], color=c, lw=1) for _, c in nuc_colours]
    fig.legend(handles, [n for n, _ in nuc_colours], loc="center right")
    fig.suptitle("Nucleotide composition around polyA sites")
    fig.supylabel("Nucleotide composition")
    fig.savefig(re.sub("bed$", "qc.pdf", output))
    plt.close(fig)


if __name__ == "__main__":
    main()
