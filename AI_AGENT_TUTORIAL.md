# Use TransTEx-Trace with an AI agent

Open this repository in an agent that can read local files and run R, or give it the repository URL. For computed answers, ask it to run the query and cite the exact file and filters it used.

## Quick start

1. Read [the data lake manifest](docs/lake/manifest.csv) for table names, row counts and join keys.
2. Use the [browser](https://pallavisurana1.github.io/TransTEx-Trace/) or the [compressed transcript catalog](docs/catalog.json.gz) for expression-class lookups. Use the lake for aggregate analysis outputs.
3. Specify a cohort, tissue and unit of analysis. For exact transcript joins, preserve the version suffix on ENST IDs.
4. Ask the agent to distinguish missing tests from zero discoveries and to report which comparisons support its answer.

### Example prompt

> Using the local TransTEx-Trace data lake, count how often each tissue and discovery group exceeded both same-sex controls. Use one row per tissue, discovery group and split. Return a table with the numerator and denominator, the R query, and the source file. Interpret the splits as internal GTEx resampling.

Run from the repository root:

```r
library(arrow)
library(dplyr)

read_parquet("docs/lake/tf_split_counts.parquet") |>
  group_by(tissue, original_group) |>
  summarise(
    above_both = sum(above_both),
    splits = n(),
    .groups = "drop"
  )
```

The spleen male-only group should return **5 of 5**. Brain should return **1 of 5**. This query covers the tissue groups with a full-sample discovery.

### Example prompt for isoforms

> Find LGALS12 in the transcript catalog. Report the versioned transcript IDs, female and male class calls, and any annotated promoter pair in `docs/traces.json`. Keep the focal and sibling promoters aligned to their correct transcript IDs. Cite the files and distinguish inferred targeting from experimental binding evidence.

Each row of `docs/catalog.json.gz` is an array with 12 fields, in this order:

| Positions (1-based) | Fields |
|---|---|
| 1–4 | Versioned ENST, versioned ENSG, gene symbol, transcript biotype |
| 5–6 | Overall class and assigned tissue |
| 7–8 | Pooled shared class and assigned tissue |
| 9–10 | Female class and assigned tissue |
| 11–12 | Male class and assigned tissue |

Tissue fields can contain several semicolon-separated values. For testis-specific transcripts, filter the Overall class to `TSp` and the tissue to `Testis`. Search for a transcript on either side of a promoter pair using `transcript_id` and `sibling`.

For reproduction, see the [R Markdown workflow](docs/analysis/reproduce.Rmd) and [lake build notebook](docs/analysis/build_lake.Rmd).
