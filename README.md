# TransTEx-Trace

Tracing tissue specificity from transcript to sibling to promoter.

[Open the GTEx v11 browser](https://pallavisurana1.github.io/TransTEx-Trace/) · [Original TransTEx browser](https://pallavisurana1.github.io/TransTEx_datasets/) · [Data lake manifest](docs/lake/manifest.csv)

TransTEx-Trace connects transcript-level expression classes with sibling isoforms of the same gene, annotated transcription starts, and selected regulatory and usage analyses. The browser indexes **385,659 GTEx v11 transcripts**, including **342 selected isoform pairs** with promoter traces. The data lake contains aggregate follow-up results for querying in R or other Parquet-compatible tools.

## Explore the browser

- Search by gene symbol, ENST transcript ID or ENSG gene ID. Search accepts stable IDs and versioned IDs.
- Filter by cohort, expression class, assigned tissue or transcript biotype. Select **Overall → TSp → Testis** for testis-specific calls in the 27-tissue analysis.
- Expand a row to see the transcript’s calls across all four cohorts and its siblings. Use **Sibling expression classes differ** to find genes whose isoforms fall into different classes in the selected cohort.
- Use **Promoter trace available** to find the selected network pairs. For example, **LGALS12** transcript `ENST00000394618.9` was TSp in the female run and TEn in the male run. Expand its adipose trace to compare its annotated start with sibling `ENST00000415491.6`.

The five classes are **TSp** (tissue-specific), **TEn** (tissue-enhanced), **Wide** (widespread), **Low** (low expression or failed specificity criteria), and **Null** (below the lower expression cutoff across tissues). The assigned-tissue filter uses the tissue field saved by the classifier. The **Overall** cohort uses 27 eligible tissues. **Pooled shared**, **Male**, and **Female** use the same 18 shared tissues. The GTEx case study used samples with RIN ≥ 7.

## Analysis and interpretation

The workflow links TransTEx classifications to count-based differential transcript usage, sibling rank comparisons, PANDA–LIONESS promoter network models, TF target-set enrichment and published cancer isoTWAS results. Each layer has its own coverage. A promoter trace records an annotated start and a selected network comparison. Binding, reciprocal isoform switching and clinical biomarker performance require separate evidence.

In the GTEx case study, the male-only spleen TF enrichments exceeded both matched same-sex controls in all five donor splits. The splits reuse GTEx donors and measure internal reproducibility. The cancer cross-reference distinguishes exact versioned transcript matches from associations involving a different isoform or the parent gene.

## Reproduce the analysis

| Notebook | Contents |
|---|---|
| [Classification and sibling analysis](docs/analysis/classification-and-siblings.Rmd) | TransTEx scoring, class summaries and sibling comparisons |
| [Promoter networks and TF enrichment](docs/analysis/networks.Rmd) | PANDA–LIONESS, target-set enrichment and control comparisons |
| [Usage and isoTWAS](docs/analysis/usage-and-isotwas.Rmd) | Transcript usage, sibling follow-up and cancer association lookup |
| [Matched-control workflow](docs/analysis/reproduce.Rmd) | Female–female control and comparison against both same-sex controls |
| [Build the data lake](docs/analysis/build_lake.Rmd) | Rebuild the Parquet tables from aggregate results |

The notebooks render in documentation mode by default. The executable notebooks accept a local GTEx `runs/` path and an `execute` parameter. Full analysis requires the original GTEx input layout and local reference databases. See the numbered script headers for arguments and inputs.

## Query the data lake

The [manifest](docs/lake/manifest.csv) lists the five tables, source paths, row counts and primary keys. The tables cover TF recurrence, split counts, test coverage, autosomal usage hits and cancer cross-references. Preserve versioned ENST IDs for exact joins. Missing values indicate unavailable measurements or tests. Zero is a recorded count. The lake contains aggregate outputs and excludes donor identifiers, sample-level expression and third-party source workbooks.

Run this example from the checkout root:

```r
library(arrow)
library(dplyr)

read_parquet("docs/lake/tf_split_counts.parquet") |>
  group_by(tissue, original_group) |>
  summarise(splits_above_both = sum(above_both), .groups = "drop")
```

## Use with AI agents

The [quick tutorial](AI_AGENT_TUTORIAL.md) includes copyable prompts, an R query and the transcript catalog schema.

## Publications and related resources

- **TransTEx** introduces the five-class transcript tissue-specificity method used here. [Bioinformatics paper](https://doi.org/10.1093/bioinformatics/btae475) · [R package source](https://github.com/pallavisurana1/TransTEx)
- **TSProm** is a complementary sequence-based model of tissue-specific promoter regulation at isoform resolution. [NAR Genomics and Bioinformatics paper](https://doi.org/10.1093/nargab/lqag050) · [Code and data](https://github.com/pallavisurana1/TSProm)
- **GTEx** provides the expression and phenotype resources. [GTEx Portal](https://gtexportal.org/home/)
- **PANDA and LIONESS** provide the network inference and sample-specific network frameworks. [PANDA paper](https://doi.org/10.1371/journal.pone.0064832) · [LIONESS paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC6463816/)
- **Cancer isoTWAS** is the published source used for the transcript-level association lookup. [Chang et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12449480/)

When using this resource, cite the methods and data sources relevant to your analysis. A separate TransTEx-Trace archive DOI can be added when available.
