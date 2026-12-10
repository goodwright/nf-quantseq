#!/usr/bin/env -S Rscript --vanilla

# Per-sample QC summary for nf-quantseq, one row per sample, with column names
# matching the Flow / DeepMind metadata schema where they exist.
#
# Inputs (comma-separated lists, all in the same sample order)
#   --samples      sample names
#   --cutadapt     cutadapt logs from adapter trimming (raw read counts)
#   --star_logs    STAR Log.final.out from the final alignment
#   --gene_counts  STAR ReadsPerGene.out.tab from the final alignment
#   --pas_counts   per-sample PAS count beds (count_pas_reads.py: site columns + read count)
#   --dedup_logs   umi_tools dedup logs from the final alignment (UMI data only)
#   --gtf          annotation, used to find rRNA genes
#
# Thresholds (sample passes only if all hold)
#   --min_unique_reads    uniquely mapped reads
#   --min_pct_unique      % uniquely mapped of reads entering alignment
#   --min_strand_frac     fraction of gene-assigned reads on the dominant strand
#   --min_genes           genes with >= --gene_min_reads reads

suppressPackageStartupMessages(library(optparse))
option_list <- list(
  make_option("--samples", type = "character"),
  make_option("--cutadapt", type = "character"),
  make_option("--star_logs", type = "character"),
  make_option("--gene_counts", type = "character"),
  make_option("--pas_counts", type = "character", default = NULL),
  make_option("--dedup_logs", type = "character", default = NULL),
  make_option("--gtf", type = "character"),
  make_option("--prefix", type = "character", default = "qc"),
  make_option("--min_unique_reads", type = "double", default = 1e6),
  make_option("--min_pct_unique", type = "double", default = 60),
  make_option("--min_strand_frac", type = "double", default = 0.8),
  make_option("--min_genes", type = "integer", default = 8000L),
  make_option("--gene_min_reads", type = "integer", default = 1L)
)
opt <- parse_args(OptionParser(option_list = option_list))
for (o in c("samples", "cutadapt", "star_logs", "gene_counts", "gtf")) {
  if (is.null(opt[[o]])) stop("--", o, " is required")
}

suppressPackageStartupMessages(library(data.table))
# data.table's multi-threaded sort (forderv) segfaults on some Flow nodes; one thread gives
# identical results and these tables are small.
setDTthreads(1L)

split_arg <- function(x) if (is.null(x) || x == "") character(0) else strsplit(x, ",")[[1]]
samples     <- split_arg(opt$samples)
cutadapt    <- split_arg(opt$cutadapt)
star_logs   <- split_arg(opt$star_logs)
gene_counts <- split_arg(opt$gene_counts)
pas_counts  <- split_arg(opt$pas_counts)
n <- length(samples)
stopifnot(length(cutadapt) == n, length(star_logs) == n, length(gene_counts) == n)
if (length(pas_counts) == 0) pas_counts <- rep(NA_character_, n)
stopifnot(length(pas_counts) == n)
dedup_logs  <- split_arg(opt$dedup_logs)
if (length(dedup_logs) == 0) dedup_logs <- rep(NA_character_, n)
stopifnot(length(dedup_logs) == n)

# % of aligned reads removed as UMI duplicates (umi_tools dedup log)
dedup_pct <- function(f) {
  if (is.na(f)) return(NA_real_)
  l <- readLines(f)
  get <- function(re) {
    hit <- regmatches(l, regexpr(re, l))
    if (length(hit) == 0) NA_real_ else as.numeric(sub(".*: ", "", hit[1]))
  }
  n_in  <- get("Input Reads: [0-9]+")
  n_out <- get("Number of reads out: [0-9]+")
  if (is.na(n_in) || is.na(n_out) || n_in == 0) NA_real_ else round(100 * (1 - n_out / n_in), 2)
}

# ---------- rRNA genes from the GTF/GFF ----------
read_rrna_genes <- function(gtf) {
  con <- if (grepl("\\.gz$", gtf)) gzfile(gtf) else file(gtf)
  lines <- readLines(con)
  close(con)
  lines <- lines[!startsWith(lines, "#")]
  f <- tstrsplit(lines, "\t", fixed = TRUE, keep = c(3L, 9L))
  attrs <- f[[2]][f[[1]] == "gene"]
  # gene_type (GENCODE) or gene_biotype (Ensembl); GTF "key value;" or GFF3 "key=value;"
  btype <- sub('.*gene_(bio)?type[ =]"?([^";]+)"?.*', "\\2", attrs)
  btype[btype == attrs] <- NA
  gid <- sub('.*gene_id[ =]"?([^";]+)"?.*', "\\1", attrs)
  unique(gid[!is.na(btype) & btype %in% c("rRNA", "Mt_rRNA", "rRNA_pseudogene")])
}
rrna_genes <- read_rrna_genes(opt$gtf)
message(length(rrna_genes), " rRNA genes found in annotation")

# ---------- parsers ----------
cutadapt_total <- function(f) {
  l <- grep("Total reads processed", readLines(f), value = TRUE)
  if (length(l) == 0) return(NA_real_)
  as.numeric(gsub("[^0-9]", "", l[1]))
}

star_log <- function(f) {
  l <- readLines(f)
  get <- function(key) {
    x <- grep(key, l, fixed = TRUE, value = TRUE)
    if (length(x) == 0) return(NA_real_)
    as.numeric(gsub("[^0-9.]", "", sub(".*\\|", "", x[1])))
  }
  list(
    input            = get("Number of input reads"),
    unique           = get("Uniquely mapped reads number"),
    pct_unique       = get("Uniquely mapped reads %"),
    pct_multi        = get("% of reads mapped to multiple loci"),
    pct_toomany      = get("% of reads mapped to too many loci"),
    avg_input_length = get("Average input read length")
  )
}

gene_qc <- function(f) {
  dt <- fread(f, header = FALSE, col.names = c("gene_id", "unstranded", "forward", "reverse"))
  genes <- dt[!startsWith(gene_id, "N_")]
  fwd <- sum(genes$forward)
  rev <- sum(genes$reverse)
  tot <- fwd + rev
  frac_fwd <- if (tot > 0) fwd / tot else NA_real_
  strand <- if (is.na(frac_fwd)) NA_character_ else if (frac_fwd >= 0.8) "forward" else if (frac_fwd <= 0.2) "reverse" else "unstranded"
  col <- if (!is.na(frac_fwd) && frac_fwd < 0.5) "reverse" else "forward"
  counts <- genes[[col]]
  list(
    frac_forward   = frac_fwd,
    dominant_frac  = if (is.na(frac_fwd)) NA_real_ else max(frac_fwd, 1 - frac_fwd),
    strand         = strand,
    gene_assigned  = sum(counts),
    rrna_reads     = sum(counts[genes$gene_id %in% rrna_genes]),
    genes_detected = sum(counts >= opt$gene_min_reads)
  )
}

pas_assigned <- function(f) {
  if (is.na(f)) return(NA_real_)
  dt <- fread(f, header = FALSE)
  sum(dt[[ncol(dt)]])
}

# ---------- assemble ----------
rows <- lapply(seq_len(n), function(i) {
  s  <- star_log(star_logs[i])
  g  <- gene_qc(gene_counts[i])
  raw <- cutadapt_total(cutadapt[i])
  pas <- pas_assigned(pas_counts[i])
  pct <- function(a, b) if (is.na(a) || is.na(b) || b == 0) NA_real_ else round(100 * a / b, 2)

  notes <- character(0)
  if (is.na(s$unique) || s$unique < opt$min_unique_reads)
    notes <- c(notes, sprintf("uniquely mapped reads %s < %s", format(s$unique, big.mark = ",", scientific = FALSE), format(opt$min_unique_reads, big.mark = ",", scientific = FALSE)))
  if (is.na(s$pct_unique) || s$pct_unique < opt$min_pct_unique)
    notes <- c(notes, sprintf("uniquely mapped %.1f%% < %s%%", s$pct_unique, opt$min_pct_unique))
  if (is.na(g$dominant_frac) || g$dominant_frac < opt$min_strand_frac)
    notes <- c(notes, sprintf("strand specificity %.2f < %s", g$dominant_frac, opt$min_strand_frac))
  if (g$genes_detected < opt$min_genes)
    notes <- c(notes, sprintf("genes detected %d < %d", g$genes_detected, opt$min_genes))

  data.table(
    sample                  = samples[i],
    raw_reads               = raw,
    reads_after_trimming    = s$input,
    pct_reads_kept_trimming = pct(s$input, raw),
    uniquely_mapped_reads   = s$unique,
    pct_mapped              = round(s$pct_unique + s$pct_multi + s$pct_toomany, 2),
    pct_uniquely_mapped     = s$pct_unique,
    pct_multimapped         = round(s$pct_multi + s$pct_toomany, 2),
    pct_rRNA                = pct(g$rrna_reads, g$gene_assigned),
    pct_duplication         = dedup_pct(dedup_logs[i]),
    gene_assigned_reads     = g$gene_assigned,
    genes_detected          = g$genes_detected,
    frac_forward_strand     = round(g$frac_forward, 4),
    strand_specificity      = round(g$dominant_frac, 4),
    inferred_strandedness   = g$strand,
    pas_assigned_reads      = pas,
    pct_reads_in_pas        = pct(pas, s$unique),
    mean_read_length_nt     = s$avg_input_length,
    qc_pass                 = length(notes) == 0,
    qc_notes                = if (length(notes) == 0) "NA" else paste(notes, collapse = "; ")
  )
})
qc <- rbindlist(rows)
fwrite(qc, paste0(opt$prefix, ".qc_summary.tsv"), sep = "\t", na = "NA", quote = FALSE, scipen = 50)

message(sum(qc$qc_pass), " of ", nrow(qc), " samples pass QC (",
        round(100 * mean(qc$qc_pass), 1), "%)")
