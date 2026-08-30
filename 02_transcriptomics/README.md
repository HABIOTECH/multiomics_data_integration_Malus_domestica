# Transcriptomics module — interface contract

The production transcriptomics scripts are being consolidated separately and are **not included in
this public release**. This directory documents the interface so the upstream and integration modules
remain coherent without pretending that missing code is present.

## Expected input

`results/04_counts/counts_matrix.tsv` from `scripts/01_upstream/04_count.sh`:

```text
gene_id    SAMPLE_1    SAMPLE_2    ...
GENE_A     120         98          ...
GENE_B     0           4           ...
```

The local `config/samples.tsv` supplies experimental metadata.

## Intended analysis

The study documentation describes:

- DESeq2 differential expression
- VST-based PCA
- adjusted p-value < 0.05
- |log2 fold change| >= 1.0
- minimum expression >10 counts in at least 3 samples
- GO/KEGG enrichment
- cross-contrast volcano and UpSet summaries

## Expected output for integration

`pathway_integration.R` works best with a table containing **all tested genes** and at least:

```text
EntrezID,log2FoldChange,padj
```

The mapping from source gene identifiers to Entrez/KEGG-compatible identifiers must retain provenance.
Do not fabricate or infer identifiers solely to satisfy the integration script.
