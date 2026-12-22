# Usage: Rscript 4_transtex_pooled_shared.R [prior results] [new results]
library(data.table)
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)))
runs_dir <- dirname(dirname(script))
args <- commandArgs(TRUE)
prior <- if (length(args)) args[1L] else file.path(runs_dir,"results/1_classification/rin7_sex_runs")
out <- if (length(args)>1L) args[2L] else file.path(runs_dir,"results/1_classification/five_class")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
design <- readRDS(file.path(prior,"1_design.rds"))
shared <- names(design$tissue_columns$female)
stopifnot(length(shared)==18L, identical(shared,names(design$tissue_columns$male)))
stats <- readRDS(file.path(prior,"1_pooled_statistics.rds"))
groups <- design$tissue_columns$pooled[shared]
stopifnot(!anyNA(match(shared,colnames(stats$probability))))
for (tissue in shared) {
    female <- design$tissue_columns$female[[tissue]]
    male <- design$tissue_columns$male[[tissue]]
    stopifnot(!length(intersect(female,male)),setequal(groups[[tissue]],c(female,male)))
}
pheno <- design$cohorts$pooled[SMTS %in% shared]
stopifnot(nrow(pheno)==sum(lengths(groups)),nrow(pheno)==10305L)
fwrite(pheno,file.path(out,"4_pooled_shared_phenotype.csv"))
design$cohorts <- list(pooled_shared=pheno)
design$tissue_columns <- list(pooled_shared=groups)
stats$probability <- stats$probability[,shared,drop=FALSE]
stats$mean_tpm <- stats$mean_tpm[,shared,drop=FALSE]
saveRDS(design,file.path(out,"1_design.rds"))
saveRDS(stats,file.path(out,"1_pooled_shared_statistics.rds"),compress=FALSE)
status <- system2(file.path(R.home("bin"),"Rscript"),
                  shQuote(c(file.path(dirname(script),"2_transtex_score.R"),out,"pooled_shared")))
if (status != 0L) stop("Shared-panel scoring failed")
