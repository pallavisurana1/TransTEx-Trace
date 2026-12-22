# Usage: Rscript 22_transtex_mapping_diagnostics.R RUNS COUNT_EXTRACT OUTPUT
library(data.table)
a <- commandArgs(TRUE)
base <- file.path(a[1],"results/4_usage_edger/sex_only_all_tsp")
p <- fread(file.path(base,"sample_design.csv"))
lib <- fread(file.path(base,"library_sizes.tsv"))
genes <- data.table(tissue=c("Brain","Nerve"),gene=c("NLGN4Y","XIST"),
                   gene_id=c("ENSG00000165246","ENSG00000229807"))
result <- rbindlist(lapply(seq_len(nrow(genes)),function(i) {
    g <- genes[i]
    d <- p[SMTS==g$tissue]
    ids <- d$SAMPID
    x <- fread(a[2],select=c("gene_id",ids))[sub("\\..*$","",gene_id)==g$gene_id]
    stopifnot(nrow(x)>0)
    raw <- colSums(as.matrix(x[,..ids]))
    d[, `:=`(expected=raw,library_size=lib$library_size[match(SAMPID,lib$SAMPID)])]
    totals <- d[,.(expected=sum(expected),library_size=sum(library_size)),by=.(SUBJID,sex)]
    totals[,cpm:=expected/library_size*1e6]
    totals[,.(donors=.N,nonzero=sum(expected>0),at_least_one_cpm=sum(cpm>=1),
        median_cpm=median(cpm),q95_cpm=unname(quantile(cpm,.95))),by=sex][, `:=`(gene=g$gene,tissue=g$tissue)]
}))
fwrite(result,file.path(a[3],"sex_chromosome_count_diagnostics.csv"))
