# nf-quantseq

Nextflow pipeline for QuantSeq REV / 3' end sequencing: polyA site (PAS) discovery
with internal priming removal, per-sample PAS counts, coverage tracks and
alternative polyadenylation (APA) quantification.

## Entry points

| Entry point | What it does | Flow schema |
|---|---|---|
| `main.nf` | Full QuantSeq analysis | `flow/schema.json` |
| `wrappers/prepare_genome/main.nf` | Genome preparation only: uncompress FASTA/GTF, `samtools faidx`, STAR index | `flow/prepare_genome.json` |

The genome preparation steps live in one subworkflow,
`subworkflows/local/prepare_genome.nf` (`PREPARE_GENOME`). The main pipeline calls
it too, and skips every step whose output is supplied (`--star_index`,
`--fasta_fai`), so on Flow the genome is prepared once by the wrapper and its
outputs are picked up by the main pipeline's `from_execution` genome section.

## Usage

The genome preparation wrapper needs the main `nextflow.config` passed with `-c`
(not included from the wrapper's config), because nf-core's `check_max()` is not
visible to tasks when it comes from an included config. On Flow the version's
config paths are `nextflow.config,wrappers/prepare_genome/nextflow.config`.
`--save_reference true` is needed on the command line for the genome files to be
published to `--outdir` (Flow collects them from the tasks either way).

```bash
# 1. Prepare the genome once
nextflow run wrappers/prepare_genome/main.nf -profile docker \
    -c nextflow.config -c wrappers/prepare_genome/nextflow.config \
    --save_reference true \
    --fasta GRCh38.primary_assembly.genome.fa.gz \
    --gtf gencode.v44.annotation.gtf.gz \
    --outdir genome_prep

# 2. Run QuantSeq, reusing the prepared genome
nextflow run main.nf -profile docker \
    --input samplesheet.csv \
    --fasta GRCh38.primary_assembly.genome.fa.gz \
    --gtf gencode.v44.annotation.gtf.gz \
    --star_index genome_prep/genome/index/star \
    --fasta_fai genome_prep/genome/GRCh38.primary_assembly.genome.fa.fai \
    --outdir results
```

`--input` is either a samplesheet CSV with columns `sample,fastq_1[,fastq_2]` (the
format Flow generates) or a FASTQ glob such as `'testdata/*.fastq.gz'`. QuantSeq
REV is processed single-end, so `fastq_2` is ignored with a warning.

Internal priming removal (`bin/remove_random_priming.py`) reads the sequence around
each polyA site from the genome FASTA given with `--fasta` (and its index), so any
assembly and chromosome naming works, e.g. GRCh38 or GRCm39 from Ensembl or GENCODE.
It is a Python port of the original `remove_random_priming.R` and writes the same BED
files byte for byte (checked on human and mouse data and on synthetic edge cases);
`--org` is no longer used.

## Read orientation

The pipeline expects sense reads that end in poly(A). Standard QuantSeq REV
libraries sequenced with the Illumina read 1 primer, as in most public data,
give antisense reads that start with poly(T) instead, often after 1-3 extra bases.
For those, set `--reverse_complement true`: after adapter trimming,
`bin/reverse_complement_reads.py` removes the extra bases before a leading poly(T)
and reverse-complements every read. A quick check: in sense data many reads end in
`AAAAA`; in antisense data many start with `TTTTT` or `GTTTTT`.

## Poly-G trimming

Two-colour Illumina instruments (NextSeq, NovaSeq, MiniSeq, iSeq) read cycles with
no signal as high-quality G, so a read whose signal dies, for example after a long
poly(T), ends in a long G run or is G throughout. `-q 10` leaves these bases, and
the reads map to many C/G-rich places. Set `--nextseq_trim true` for such data:
adapter trimming then uses cutadapt `--nextseq-trim=10`, which treats trailing Gs as
low quality. On GSE164958 (NextSeq 500, mouse QuantSeq REV) about a quarter of
reads were mostly G; with the option, unique mapping rose from 44% to 51% and
multimapping fell from 32% to 22%, with almost no loss of other reads.

## Key parameters

| Parameter | Default | Description |
|---|---|---|
| `--minreads` | 2 | Min reads for a PAS cluster |
| `--clusterdist` | 200 | Distance (nt) for merging PAS and assigning reads |
| `--pas` / `--apa` / `--nopas` | 0.5 / 0.4 / 0.3 | Internal priming A-content thresholds |
| `--reverse_complement` | false | Reads are antisense (start with poly(T)); see Read orientation |
| `--nextseq_trim` | false | Data from a two-colour instrument (NextSeq, NovaSeq); see Poly-G trimming |
| `--ensembl` | false | GTF is Ensembl rather than GENCODE |
| `--save_reference` | false | Publish genome preparation outputs (always on in the wrapper) |
| `--skip_apa` | false | Skip APA quantification |
| `--apa_min_pas_reads` | 10 | Min reads per PAS summed over samples |
| `--apa_min_gene_reads` | 10 | Min reads per gene per sample for gene-level metrics |
| `--apa_utr3_only` | true | Gene-level APA metrics from 3' UTR PAS only |
| `--qc_min_unique_reads` / `--qc_min_pct_unique` / `--qc_min_strand_frac` / `--qc_min_genes` | 1M / 60 / 0.8 / 8000 | QC pass thresholds |

## QC summary

`QC_SUMMARY` (`bin/qc_summary.R`) writes `results/qc/quantseq.qc_summary.tsv`, one
row per sample, using the metadata-schema column names where they exist:
raw reads (cutadapt), reads after trimming, uniquely mapped reads, `pct_mapped`,
`pct_uniquely_mapped`, `pct_multimapped`, `pct_rRNA` (reads on rRNA/Mt_rRNA
genes as a % of gene-assigned reads), genes detected, strand specificity and
`inferred_strandedness` (from STAR `ReadsPerGene.out.tab`), reads in PAS
clusters, `qc_pass` and `qc_notes`.

`qc_pass` is true only if all of these hold (defaults, all settable):
`--qc_min_unique_reads 1000000`, `--qc_min_pct_unique 60`,
`--qc_min_strand_frac 0.8`, `--qc_min_genes 8000`.

Caveats: STAR keeps uniquely mapped reads only (`--outFilterMultimapNmax 1`),
so multi-copy rRNA is under-counted in `pct_rRNA`. `pct_duplication` is
reported as NA: without UMIs, duplicate rates on 3' end data mostly reflect
expression, not PCR duplication.

## APA quantification

`APA_QUANTIFY` (`modules/local/apa_quantify.nf`, `bin/apa_quantify.R`) combines
the per-sample PAS counts from `GENERATE_COUNT_TABLE` and writes to `results/apa/`:

- `apa.pas_counts.tsv`: PAS x sample raw counts with gene/region annotation
- `apa.pas_cpm.tsv`: the same as CPM of PAS-assigned reads
- `apa.pas_usage.tsv`: relative usage of each PAS within its gene (genes with
  at least 2 PAS), with PAS ranked 5' to 3'
- `apa.gene_apa.tsv`: per gene and sample, the proximal and distal reads,
  `distal_usage` = distal / (proximal + distal), `log2_distal_proximal`, and the
  read-weighted mean PAS position relative to the proximal PAS (absolute and
  scaled 0-1)
- `apa.apa_summary.tsv`: per-sample summary

Differential APA between conditions is not done in the pipeline yet; the
count matrix is designed to feed DEXSeq/DRIMSeq-style tests downstream.
