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

```bash
# 1. Prepare the genome once
nextflow run wrappers/prepare_genome/main.nf -profile docker \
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
    --org human \
    --outdir results
```

`--input` is either a samplesheet CSV with columns `sample,fastq_1[,fastq_2]` (the
format Flow generates) or a FASTQ glob such as `'testdata/*.fastq.gz'`. QuantSeq
REV is processed single-end, so `fastq_2` is ignored with a warning.

`--org` (`human`, `mouse` or `rat`) selects the BSgenome used for polyA signal
scanning (UCSC hg38/mm10/rn6), so the genome FASTA must use UCSC-style
chromosome names (`chr1`, ...), as GENCODE does.

## Key parameters

| Parameter | Default | Description |
|---|---|---|
| `--minreads` | 2 | Min reads for a PAS cluster |
| `--clusterdist` | 200 | Distance (nt) for merging PAS and assigning reads |
| `--pas` / `--apa` / `--nopas` | 0.5 / 0.4 / 0.3 | Internal priming A-content thresholds |
| `--ensembl` | false | GTF is Ensembl rather than GENCODE |
| `--save_reference` | false | Publish genome preparation outputs (always on in the wrapper) |
| `--skip_apa` | false | Skip APA quantification |
| `--apa_min_pas_reads` | 10 | Min reads per PAS summed over samples |
| `--apa_min_gene_reads` | 10 | Min reads per gene per sample for gene-level metrics |
| `--apa_utr3_only` | true | Gene-level APA metrics from 3' UTR PAS only |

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
