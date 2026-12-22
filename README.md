# TransTEx-Trace

Tracing tissue specificity from transcript to sibling to promoter.

The lake contains derived aggregate research outputs. The manifest gives the
path, grain and key of each table. Parquet uses typed columns suitable for Arrow
and DuckDB. Stable ENST IDs connect transcript resources across releases. Preserve
versioned IDs for exact isoform joins. A missing value represents an unavailable
measurement or test. A zero records a measured count.

The lake excludes donor identifiers, sample-level expression and third-party
source workbooks. Analysis requires a local GTEx runs tree and the external
TF databases. See analysis/reproduce.Rmd. Rendering the notebook displays the
workflow by default. Enable execution explicitly to rerun the analyses.

The enrichment tables describe database target-set overlap. The donor splits
reuse the GTEx cohort and describe internal reproducibility.
