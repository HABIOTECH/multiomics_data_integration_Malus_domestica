# Configuration

## Public vs local files

The repository ships only templates. Create local runtime files before analysis:

```bash
cp config/config.example.sh config/config.sh
cp config/samples.example.tsv config/samples.tsv
```

`config/config.sh` and `config/samples.tsv` are gitignored. Do not commit real paths,
sequencing identifiers, client metadata, or FASTQ filenames.

## `samples.tsv`

The sample sheet is the source of truth for experimental design. Shell scripts read the
first seven required tab-separated columns; optional columns may follow them.

| Column | Required | Meaning |
|---|---|---|
| `sample_id` | yes | Unique local sequencing/sample identifier |
| `tissue` | yes | Tissue code |
| `genotype` | yes | Genotype/rootstock code |
| `condition` | yes | Experimental condition |
| `replicate` | yes | Biological replicate number |
| `fastq_1` | yes | R1 filename relative to `RAW_DIR` |
| `fastq_2` | yes | R2 filename relative to `RAW_DIR` |

The included `samples.example.tsv` documents the 36-sample factorial design using synthetic
IDs. Replace those IDs and filenames only in your private `samples.tsv`.

For the default design, contrast labels are `<tissue>_<genotype>_AF_vs_BF`, giving six
comparisons. The metabolomics batch runner derives groups dynamically from the sample sheet.

## `config.sh`

Edit paths and resource values locally. The counting step converts the supplied GFF3 to GTF
with `gffread`, checks for exon-level `gene_id` attributes, and then runs featureCounts using
`-t exon -g gene_id` to avoid ambiguous transcript-level grouping.
