# Pipeline SOP — multi-omics analysis

## 1. Scope

This public repository is a reproducible **reference implementation** for a factorial multi-omics
abiotic-stress study in grafted apple. It contains RNA-seq upstream processing, metabolomics analysis,
and pathway-integration code. The production transcriptomics module is not yet included, so this
release should not be described as fully end-to-end reproducible.

The design template represents 3 tissues × 2 genotypes × 2 conditions × 3 biological replicates =
36 samples and six default `AF_vs_BF` contrasts.

## 2. Data policy

Only code, templates, synthetic metadata, and documentation belong in the public repository. Real
sample IDs, FASTQ filenames, raw data, count/peak matrices, outputs, client metadata, and reports remain
local or are referenced through an authorized public archive.

## 3. Upstream RNA-seq

| Step | Script | Tool | Main output |
|---|---|---|---|
| 1 | `01_qc.sh` | FastQC, MultiQC | raw-read QC |
| 2 | `02_trim.sh` | fastp | trimmed paired FASTQ + reports |
| 3 | `03_align.sh` | HISAT2, SAMtools | sorted/indexed BAM + mapping reports |
| 4 | `04_count.sh` | gffread, featureCounts | genes × samples count matrix |

### Design decisions

- Every script reads the sample sheet instead of hard-coding sample names.
- Required inputs are strict: missing FASTQ/BAM files abort the relevant all-sample step.
- Trimming parameters are uniform across samples unless an exception is explicitly documented.
- Alignment streams directly to `samtools sort`; no intermediate SAM files are retained.
- Counting converts GFF3 to GTF and validates exon-level `gene_id` before featureCounts. This avoids
  assuming that a GFF3 `Parent` field is necessarily a gene identifier.
- Scheduler CPU allocations override the local `THREADS` setting automatically.

## 4. Transcriptomics

The implementation is pending consolidation from the production analyst's working files. The intended
study criteria documented in the project report are:

| Parameter | Value |
|---|---:|
| adjusted p-value | < 0.05 |
| absolute log2 fold change | >= 1.0 |
| minimum expression | >10 counts in >=3 samples |
| GO enrichment FDR | < 0.05 |

The public repository currently documents only the expected input/output contract in
`scripts/02_transcriptomics/README.md`.

## 5. Metabolomics

### Per-contrast workflow

`run_comparison.R` executes:

1. MetaboAnalystR sanity/preprocessing route, half-minimum replacement, IQR filtering, median
   normalization, and log2 transformation
2. PCA
3. PLS-DA + cross-validation + 100-permutation test
4. two-sample t-test, fold change, volcano
5. top significant up/down metabolites
6. heatmap, hierarchical clustering, correlation
7. export of per-feature result tables

Historical significance is defined as raw `p < 0.05` and linear fold change `>=1.5`.

### Important limitation

The original report also describes an explicit removal of features with >20% missing values or
detection in fewer than 3 samples. `global_overview.R` implements those rules explicitly for the
all-sample PCA. The per-contrast MetaboAnalystR route does not independently reproduce that exact
filter because MetaboAnalystR's input/sanity behavior is version-sensitive. This difference must remain
visible in documentation.

### PLS-DA

PLS-DA is supervised and can visually separate small groups even without robust signal. The scripted
workflow therefore adds cross-validation and a 100-permutation test. VIP >1.5 is an interpretive
criterion from the study report; the script plots ranked VIP features rather than using VIP alone as a
formal significance test.

### Multiple testing

The historical metabolomics analysis used unadjusted p-values. That choice is retained for historical
comparability but can materially inflate false positives in large feature tables. New analyses should
normally begin with FDR control.

## 6. Cross-contrast metabolomics

`global_overview.R` consumes the per-contrast exported tables and can generate:

- multi-cluster fold-change visualization
- significant-metabolite set files
- UpSet matrix/plot
- Venn-ready set exports
- optional all-sample PCA when a combined matrix is supplied

The sample metadata reader ignores `#` comment lines and validates that every metadata sample is
present in the combined matrix before PCA.

## 7. Gene–metabolite integration

`pathway_integration.R` requires:

- gene table: `EntrezID`, `log2FoldChange`, preferably `padj`
- metabolite table: `KEGG` compound ID plus `log2FC` or `log2.FC.`
- explicit KEGG organism code via `--organism`

The script overlays gene/metabolite fold changes on seven study pathways, performs gene-side KEGG
over-representation analysis, and writes pathway feature summaries.

### Integration safeguards

- `--organism` is required rather than defaulting to generic KEGG orthology.
- Entrez IDs are passed to `enrichKEGG` using `keyType="ncbi-geneid"`.
- If `padj` exists, gene selection uses both adjusted p-value and fold change; otherwise the script warns
  and falls back to fold change.
- Metabolite KEGG IDs must already be annotated. The repository does not invent mappings.
- KEGG calls require network access and may change as KEGG annotations evolve.

## 8. Seven study pathways

- Vitamin B6 metabolism
- Galactose metabolism
- Starch and sucrose metabolism
- Alanine, aspartate and glutamate metabolism
- Glycerophospholipid metabolism
- Phenylpropanoid biosynthesis
- Plant hormone signal transduction

## 9. Known gaps

1. Production DESeq2/GO/KEGG transcriptomics scripts are not yet in this release.
2. Source gene-ID → Entrez/KEGG mapping is not scripted here.
3. Metabolite name/feature → KEGG compound mapping is not scripted here.
4. MetaboAnalystR plotting APIs are version-sensitive; the code was written against 3.3.0.
5. Full execution cannot be CI-tested without authorized project data and the required reference files.

These gaps are documented deliberately. They should not be hidden by example outputs or hard-coded
results.
