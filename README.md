# multiomics_data_integration_Malus_domestica

A code-first reference workflow for RNA-seq preprocessing, untargeted LC-MS metabolomics,
and gene–metabolite pathway integration in a factorial abiotic-stress study in grafted apple.

> **Public-repository policy:** this repository contains analysis code, configuration templates,
> synthetic metadata, and documentation. It does **not** distribute raw FASTQ files, production
> sample identifiers, client metadata, full peak tables, count matrices, or confidential reports.

## 👥 Research Team
Bioinformatics team - Horizon Science Communication LLC
https://www.horizon-sci-comm.us/bioinformatics-services

- Hesham Abdullah, PhD 
- Abeer Farag, PhD    
- Ahmed Abdelmaksoud
- Mai Mohamed Salah


**Project Overview**

![Multi-omics analysis pipeline](hsc-malus-multiomics-github-ready.png)

## Experimental design represented by the templates

The documented study design contains **36 samples**:

- 3 tissues
- 2 genotypes/rootstocks
- 2 conditions
- 3 biological replicates per tissue × genotype × condition cell
- 6 default `AF_vs_BF` contrasts (one per tissue × genotype group)

`config/samples.example.tsv` represents that structure with **synthetic IDs only**. Real IDs and
FASTQ filenames belong in the gitignored local file `config/samples.tsv`.

## Current module status

| Module | Status | Main tools |
|---|---|---|
| `01_upstream` | Included | FastQC, MultiQC, fastp, HISAT2, SAMtools, featureCounts |
| `02_transcriptomics` | Interface documented; implementation pending consolidation | DESeq2, clusterProfiler, GOseq |
| `03_metabolomics` | Included | MetaboAnalystR, ggplot2, UpSetR |
| `04_integration` | Included, requires pre-annotated IDs | Pathview, KEGGREST, clusterProfiler |

The repository therefore documents the whole analysis architecture but does **not** currently claim
that the transcriptomics stage is independently reproducible from this public release alone.

## Repository layout

```text
.
├── README.md
├── LICENSE
├── CITATION.cff
├── .gitignore
├── config/
│   ├── README.md
│   ├── config.example.sh
│   └── samples.example.tsv
├── envs/
│   ├── environment.yml
│   └── install_r_packages.R
├── scripts/
│   ├── utils/common.sh
│   ├── 01_upstream/
│   │   ├── 01_qc.sh
│   │   ├── 02_trim.sh
│   │   ├── 03_align.sh
│   │   └── 04_count.sh
│   ├── 02_transcriptomics/README.md
│   ├── 03_metabolomics/
│   │   ├── run_comparison.R
│   │   ├── run_all_comparisons.sh
│   │   ├── metabolomics_steps.R
│   │   └── global_overview.R
│   └── 04_integration/pathway_integration.R
└── docs/
    ├── PIPELINE_SOP.md
    └── figures/multiomics_analysis_pipeline.png
```

## Quick start

### 1. Create the environment

```bash
conda env create -f envs/environment.yml
conda activate hsc-malus
Rscript envs/install_r_packages.R
```

The metabolomics module was written against **MetaboAnalystR 3.3.0**. Install a compatible source
release before running `scripts/03_metabolomics/`; later major releases changed several plotting
function signatures.

### 2. Create private local configuration

```bash
cp config/config.example.sh config/config.sh
cp config/samples.example.tsv config/samples.tsv
```

Edit both local files. They are excluded by `.gitignore`.

### 3. Run RNA-seq upstream processing

```bash
bash scripts/01_upstream/01_qc.sh
bash scripts/01_upstream/02_trim.sh
bash scripts/01_upstream/03_align.sh
bash scripts/01_upstream/04_count.sh
```

The same scripts can be submitted through SLURM where appropriate. When SLURM is present, the shared
helper uses `SLURM_CPUS_PER_TASK`; local runs use `THREADS` from `config/config.sh`.

`04_count.sh` deliberately converts the source GFF3 to GTF with `gffread`, validates exon records for
an explicit `gene_id`, and then quantifies with featureCounts. Missing required FASTQs/BAMs are fatal
rather than silently producing partial matrices.

### 4. Run metabolomics

For one contrast:

```bash
Rscript scripts/03_metabolomics/run_comparison.R \
  --data /path/to/SL_G1_peak_table.csv \
  --contrast SL_G1_AF_vs_BF \
  --outdir results/07_metabolomics/SL_G1
```

For every tissue × genotype group represented in the local sample sheet:

```bash
bash scripts/03_metabolomics/run_all_comparisons.sh
```

A combined all-sample intensity matrix can optionally be supplied through `GLOBAL_META_MATRIX` in
`config/config.sh` to generate the cross-sample PCA.

### 5. Run pathway integration

Integration expects analysis-level, already annotated tables rather than raw data:

```bash
Rscript scripts/04_integration/pathway_integration.R \
  --genes /path/to/all_tested_genes_with_entrez.csv \
  --metabolites /path/to/annotated_metabolites_with_kegg.csv \
  --organism <KEGG_ORGANISM_CODE> \
  --outdir results/08_integration/SL_G1
```

Required columns:

- genes: `EntrezID`, `log2FoldChange`; `padj` is strongly recommended
- metabolites: `KEGG` and either `log2FC` or `log2.FC.`; `p_value` or `significant` is optional

KEGG/pathview operations require network access. Gene-ID and metabolite-to-KEGG annotation provenance
must be documented outside this script.

## Reproducibility and interpretation notes

- The study's RNA-seq decision thresholds are documented as `padj < 0.05` and
  `|log2FC| >= 1.0`.
- Per-contrast metabolomics significance follows the historical analysis: raw two-sample
  `p < 0.05` plus linear fold change `>= 1.5`.
- Raw metabolomics p-values can inflate false positives when many features are tested. For new studies,
  FDR control should generally be preferred even if it no longer reproduces historical figure counts.
- PLS-DA is supervised. This implementation adds cross-validation and a 100-permutation test; visual
  separation alone should not be treated as evidence of a treatment effect.
- The study report described an explicit >20% missingness / <3-sample detection filter. The global PCA
  implements those thresholds directly. The per-contrast MetaboAnalystR module relies on
  MetaboAnalystR's version-sensitive sanity/preprocessing route and should not be described as a
  byte-for-byte reconstruction of the original GUI session.

See [`docs/PIPELINE_SOP.md`](docs/PIPELINE_SOP.md) for details and known gaps.

## Data availability

This repository is intentionally **code-only**. Data needed to run the workflow must be supplied by an
authorized user or obtained from the appropriate public archive if/when an accession is released.

Do not commit production `config/samples.tsv`, raw reads, BAMs, reference files, count matrices, peak
tables, result directories, scheduler logs, or client reports.

## Citation

Citation metadata are provided in [`CITATION.cff`](CITATION.cff).

## License

Code in this repository is released under the MIT License. See [`LICENSE`](LICENSE).
