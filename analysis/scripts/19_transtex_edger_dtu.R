# Usage: Rscript 19_transtex_edger_dtu.R RUNS OUTPUT
library(data.table)
library(edgeR)
args <- commandArgs(TRUE)
runs <- args[1]; out <- args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dtu <- file.path(runs,"results/4_usage_edger/dtu_blood_breast")
net <- file.path(runs,"results/3_fig2_network_tf","all_tsp","netzoopy")
counts <- fread(file.path(dtu,"dtu_expected_counts.tsv"))
drim <- fread(file.path(dtu,"dtu_transcript_tests.csv"))
effects <- fread(file.path(dtu,"dtu_sibling_effects.csv"))
tx <- genes <- list()
for (site in unique(drim$tissue)) {
    samples <- fread(file.path(net,paste0("lioness_",site,"_design.csv")))
    samples[,sex:=factor(sex,levels=c("Male","Female"))]
    ids <- samples$SAMPID
    design <- model.matrix(~SMRIN+factor(AGE)+sex,samples)
    stopifnot(!anyDuplicated(samples$SUBJID),qr(design)$rank==ncol(design))
    # Match the DRIMSeq feature screen, including all eligible siblings.
    features <- drim[tissue==site,.(gene_id,transcript_id=feature_id)]
    stopifnot(!anyDuplicated(features$transcript_id))
    ri <- match(features$transcript_id,counts$transcript_id)
    stopifnot(!anyNA(ri))
    y <- round(as.matrix(counts[ri,..ids]))
    rownames(y) <- features$transcript_id
    # The extracted matrix is target-only. Avoid estimating global library
    # factors from it. Hold the exposure constant for this within-gene
    # contrast and use the count model as a sensitivity analysis.
    d <- DGEList(y,genes=as.data.frame(features),lib.size=rep(1e6,ncol(y)))
    d <- estimateDisp(d,design,robust=TRUE)
    fit <- glmQLFit(d,design,robust=TRUE,legacy=TRUE)
    # edgeR 4.2 names its DGE-specific diffSplice implementation diffSpliceDGE.
    test <- diffSpliceDGE(fit,coef="sexFemale",geneid="gene_id",
                          exonid="transcript_id",verbose=FALSE)
    tx[[site]] <- as.data.table(topSpliceDGE(test,test="exon",number=Inf))[,tissue:=site]
    genes[[site]] <- as.data.table(topSpliceDGE(test,test="Simes",number=Inf))[,tissue:=site]
}
t <- rbindlist(tx)
g <- rbindlist(genes)
t[,edgeR_FDR:=p.adjust(P.Value,"BH")]
g[,edgeR_gene_FDR:=p.adjust(P.Value,"BH")]
fwrite(t,file.path(out,"edger_transcript_tests.csv"))
fwrite(g,file.path(out,"edger_gene_tests.csv"))
compare <- merge(drim[,.(tissue,gene_id,transcript_id=feature_id,drim_p=pvalue,
                          stageR_gene=stage_gene,stageR_transcript=stage_transcript)],
                 t[,.(tissue,gene_id,transcript_id,edgeR_logFC=logFC,edgeR_p=P.Value,edgeR_FDR)],
                 by=c("tissue","gene_id","transcript_id"),all=TRUE)
fwrite(compare,file.path(out,"edger_drimseq_comparison.csv"))
plot_rows <- merge(effects,compare[,.(tissue,transcript_id,edgeR_FDR)],
                   by=c("tissue","transcript_id"),all.x=TRUE)
plot_rows[, method:=fcase(stage_transcript<=.05 & edgeR_FDR<=.05,"Both",
    stage_transcript<=.05,"stageR",edgeR_FDR<=.05,"edgeR",default=NA_character_)]
fwrite(plot_rows,file.path(out,"figure2e_method_comparison.csv"))
