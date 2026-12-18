#!/usr/bin/env -S Rscript --vanilla

# Quantify alternative polyadenylation (APA) from QuantSeq REV PAS read counts.
#
# Inputs
#   --counts        comma-separated list of per-sample count files, the output of
#                   count_pas_reads.py on the annotated PAS clusters (each read
#                   counted once, at its 3' end)
#                   (10 columns: chr, start, end, name, score, strand, gene_id,
#                   gene_name, region, count)
#   --samples       comma-separated sample names, same order as --counts
#   --prefix        output prefix
#   --min_pas_reads minimum total reads across all samples for a PAS to be kept
#   --min_gene_reads minimum reads in a sample for a gene's APA metrics to be
#                   reported in that sample (otherwise NA)
#   --utr3_only     restrict gene-level APA metrics to PAS annotated in 3' UTRs
#                   (tandem 3' UTR APA). PAS usage is always reported for all
#                   genic PAS.
#
# Outputs
#   <prefix>.pas_counts.tsv       PAS x sample raw count matrix with annotation
#   <prefix>.pas_cpm.tsv          same, counts per million of PAS-assigned reads
#   <prefix>.pas_usage.tsv        relative usage of each PAS within its gene
#                                 (genes with >= 2 PAS), PAS ordered 5'->3'
#   <prefix>.gene_apa.tsv         long table, one row per gene x sample:
#                                 n_pas, total reads, proximal/distal reads,
#                                 distal usage (distal / (proximal + distal)),
#                                 log2 distal/proximal ratio and weighted mean
#                                 PAS position relative to the proximal PAS (nt);
#                                 then top-2 distal usage: distal / (proximal + distal)
#                                 over the gene's two most-used PAS (by reads summed
#                                 over all samples), ordered 5'->3', reported when
#                                 those two have >= --min_gene_reads in the sample.
#                                 The first-vs-last-PAS distal usage swings with weak
#                                 edge sites, so it depends on the site set; the
#                                 top-2 measure does much less.
#   <prefix>.apa_summary.tsv      per-sample summary

suppressPackageStartupMessages(library(optparse))
option_list <- list(
  make_option("--counts", type = "character", help = "Comma-separated per-sample PAS count files"),
  make_option("--samples", type = "character", help = "Comma-separated sample names (same order as --counts)"),
  make_option("--prefix", type = "character", default = "apa", help = "Output prefix [default %default]"),
  make_option("--min_pas_reads", type = "integer", default = 10L, help = "Min total reads per PAS across samples [default %default]"),
  make_option("--min_gene_reads", type = "integer", default = 10L, help = "Min reads per gene per sample for APA metrics [default %default]"),
  make_option("--utr3_only", action = "store_true", default = FALSE, help = "Gene-level metrics from 3' UTR PAS only")
)
opt <- parse_args(OptionParser(option_list = option_list))
if (is.null(opt$counts) || is.null(opt$samples)) stop("--counts and --samples are required")

suppressPackageStartupMessages(library(data.table))
# data.table's multi-threaded sort (forderv) segfaults on some Flow nodes; one thread gives
# identical results and these tables are small.
setDTthreads(1L)

files   <- strsplit(opt$counts, ",")[[1]]
samples <- strsplit(opt$samples, ",")[[1]]
if (length(files) != length(samples)) stop("--counts and --samples must have the same length")
if (anyDuplicated(samples)) stop("Sample names must be unique")

anno_cols <- c("chr", "start", "end", "name", "score", "strand", "gene_id", "gene_name", "region")

# ==========
# Build PAS x sample matrix
# ==========

read_counts <- function(f, s) {
  # gene_name is empty for genes without a name: keep it character ("" not NA), even
  # in a file where every name is empty
  dt <- fread(f, header = FALSE, sep = "\t", colClasses = list(character = 8))
  if (ncol(dt) != 10) stop(f, ": expected 10 columns, found ", ncol(dt))
  setnames(dt, c(anno_cols, "count"))
  dt[, sample := s]
  dt
}
long <- rbindlist(Map(read_counts, files, samples))

# PAS position = cluster 3' end on its strand (1-based)
long[, pas_pos := ifelse(strand == "+", end, start + 1L)]
long[, pas_id := paste(chr, pas_pos, strand, sep = ":")]

counts <- dcast(long, pas_id + chr + start + end + strand + pas_pos + gene_id + gene_name + region ~ sample,
                value.var = "count", fill = 0, fun.aggregate = sum)
setcolorder(counts, c("pas_id", "chr", "start", "end", "strand", "pas_pos", "gene_id", "gene_name", "region", samples))
setorder(counts, chr, start)

fwrite(counts, paste0(opt$prefix, ".pas_counts.tsv"), sep = "\t", quote = FALSE)

lib_size <- colSums(as.matrix(counts[, ..samples]))
cpm <- copy(counts)
for (s in samples) set(cpm, j = s, value = if (lib_size[[s]] > 0) cpm[[s]] / lib_size[[s]] * 1e6 else NA_real_)
fwrite(cpm, paste0(opt$prefix, ".pas_cpm.tsv"), sep = "\t", quote = FALSE)

# ==========
# PAS usage within genes
# ==========

genic <- counts[gene_id != "intergenic" & region != "Intergenic"]
genic[, total_reads := rowSums(.SD), .SDcols = samples]
genic <- genic[total_reads >= opt$min_pas_reads]
genic[, total_reads := NULL]

# Order PAS 5' -> 3' along the transcript: increasing on +, decreasing on -
genic[, ord := ifelse(strand == "+", pas_pos, -pas_pos)]
setorder(genic, gene_id, ord)
genic[, `:=`(pas_rank = seq_len(.N), n_pas = .N), by = gene_id]

multi <- genic[n_pas >= 2]
usage <- copy(multi)
for (s in samples) set(usage, j = s, value = as.numeric(usage[[s]]))
for (s in samples) {
  usage[, (s) := {
    tot <- sum(get(s))
    if (tot > 0) get(s) / tot else NA_real_
  }, by = gene_id]
}
usage[, ord := NULL]
setcolorder(usage, c("pas_id", "chr", "start", "end", "strand", "pas_pos", "gene_id", "gene_name", "region", "pas_rank", "n_pas", samples))
fwrite(usage, paste0(opt$prefix, ".pas_usage.tsv"), sep = "\t", na = "NA", quote = FALSE)

# ==========
# Gene-level APA metrics
# ==========

gl <- if (opt$utr3_only) genic[region == "UTR3"] else copy(genic)
gl[, `:=`(pas_rank = seq_len(.N), n_pas = .N), by = gene_id]
gl <- gl[n_pas >= 2]
# Rank PAS by reads summed over all samples (ties: the 3'-most) for the top-2 measure
gl[, run_reads := rowSums(.SD), .SDcols = samples]
gl[, top_rank := frank(list(-run_reads, -ord), ties.method = "first"), by = gene_id]

gene_long <- melt(gl, id.vars = c("gene_id", "gene_name", "strand", "pas_pos", "pas_rank", "n_pas", "top_rank"),
                  measure.vars = samples, variable.name = "sample", value.name = "reads",
                  variable.factor = FALSE)

gene_apa <- gene_long[, {
  prox_pos <- pas_pos[pas_rank == 1L]
  dist_nt  <- abs(pas_pos - prox_pos)
  tot      <- sum(reads)
  prox     <- reads[pas_rank == 1L]
  dist     <- reads[pas_rank == max(pas_rank)]
  ok       <- tot >= opt$min_gene_reads
  t2       <- which(top_rank <= 2L)
  t2       <- t2[order(pas_rank[t2])]
  prox2    <- reads[t2[1]]
  dist2    <- reads[t2[2]]
  ok2      <- (prox2 + dist2) >= opt$min_gene_reads && (prox2 + dist2) > 0
  # reads and dist_nt are integers: multiply as doubles, or reads x distance
  # past 2^31 (e.g. 1e6 reads 3 kb downstream) overflows to NA
  wsum     <- sum(as.numeric(reads) * dist_nt)
  list(
    n_pas                   = n_pas[1],
    utr_span_nt             = max(dist_nt),
    total_reads             = tot,
    proximal_reads          = prox,
    distal_reads            = dist,
    distal_usage            = if (ok && (prox + dist) > 0) dist / (prox + dist) else NA_real_,
    log2_distal_proximal    = if (ok) log2((dist + 1) / (prox + 1)) else NA_real_,
    weighted_mean_pos_nt    = if (ok) wsum / tot else NA_real_,
    relative_mean_pos       = if (ok && max(dist_nt) > 0) wsum / tot / max(dist_nt) else NA_real_,
    top2_proximal_pos       = pas_pos[t2[1]],
    top2_distal_pos         = pas_pos[t2[2]],
    top2_proximal_reads     = prox2,
    top2_distal_reads       = dist2,
    top2_distal_usage       = if (ok2) dist2 / (prox2 + dist2) else NA_real_
  )
}, by = .(gene_id, gene_name, sample)]
setorder(gene_apa, gene_id, sample)
fwrite(gene_apa, paste0(opt$prefix, ".gene_apa.tsv"), sep = "\t", na = "NA", quote = FALSE)

# ==========
# Summary
# ==========

summary_dt <- data.table(
  sample              = samples,
  pas_assigned_reads  = as.numeric(lib_size[samples]),
  pas_detected        = sapply(samples, function(s) sum(counts[[s]] > 0)),
  genes_multi_pas     = uniqueN(multi$gene_id),
  genes_apa_quantified = sapply(samples, function(s) gene_apa[sample == s & !is.na(distal_usage), .N]),
  median_distal_usage = sapply(samples, function(s) gene_apa[sample == s, median(distal_usage, na.rm = TRUE)]),
  genes_top2_quantified = sapply(samples, function(s) gene_apa[sample == s & !is.na(top2_distal_usage), .N]),
  median_top2_distal_usage = sapply(samples, function(s) gene_apa[sample == s, median(top2_distal_usage, na.rm = TRUE)])
)
fwrite(summary_dt, paste0(opt$prefix, ".apa_summary.tsv"), sep = "\t", na = "NA", quote = FALSE)

message("PAS: ", nrow(counts), " total, ", nrow(genic), " genic after filtering, ",
        uniqueN(multi$gene_id), " genes with >= 2 PAS; ",
        uniqueN(gl$gene_id), " genes used for gene-level APA metrics")
