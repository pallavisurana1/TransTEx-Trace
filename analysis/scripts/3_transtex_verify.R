# Usage: Rscript 3_transtex_verify.R [results directory] [LCM header gzip]
library(data.table)
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)))
args <- commandArgs(TRUE)
out <- if (length(args)) args[1L] else file.path(dirname(dirname(script)), "results/1_classification/rin7_sex_runs")
design <- readRDS(file.path(out,"1_design.rds"))
prefix <- c(pooled="1_pooled",female="2_female",male="2_male")
eligibility <- fread(file.path(out,"1_tissue_eligibility.csv"))
# Google Cloud Storage MD5 for the public 2025-08-22 v11 transcript TPM object.
expected_md5 <- "8b1346ab46afab2ff04f02534b98191f"
actual_md5 <- unname(tools::md5sum(design$source))
stopifnot(identical(actual_md5,expected_md5))
lcm_ids <- NULL
if (length(args)>=2L) {
    lcm <- gzfile(args[2L],"rt")
    lcm_ids <- strsplit(readLines(lcm,n=3L)[3L],"\t",fixed=TRUE)[[1L]][-(1:2)]
    close(lcm)
    stopifnot(length(lcm_ids)==172L,all(lcm_ids %in% design$header))
}
calls <- list()
audit <- rbindlist(lapply(names(prefix),function(name) {
    pre <- prefix[[name]]
    pheno <- fread(file.path(out,paste0("1_",name,"_phenotype.csv")))
    stopifnot(all(pheno$SMRIN>=7), all(pheno$SAMPID %in% design$header),
              !anyDuplicated(pheno$SAMPID),
              identical(pheno$SAMPID,design$cohorts[[name]]$SAMPID))
    listed_tissues <- if (name=="pooled") eligibility[pooled_included==TRUE,SMTS] else
                                            eligibility[shared_included==TRUE,SMTS]
    stopifnot(setequal(listed_tissues,pheno$SMTS),all(table(pheno$SMTS)>=50L))
    if (name!="pooled") stopifnot(all(pheno$SEX==c(female=2L,male=1L)[[name]]))

    result <- fread(file.path(out,paste0(pre,"_transtex.csv")))
    tsp <- fread(file.path(out,paste0(pre,"_TSp.csv")))
    stopifnot(nrow(result)==385659L,!anyDuplicated(result$transcript_id),
              identical(tsp,result[classification=="TSp"]),
              all(result[classification %in% c("TSp","TEn"),log2_fc_max>=1 & empirical_p<=0.05]),
              !any(result$status=="awaiting_EMP_p"),
              all(tsp$tissue_set %in% listed_tissues))
    calls[[name]] <<- result
    data.table(cohort=name,samples=nrow(pheno),donors=uniqueN(pheno$SUBJID),
               tissue_groups=uniqueN(pheno$SMTS),transcripts=nrow(result),
               TSp=nrow(tsp),TEn=sum(result$classification=="TEn"),
               LCM_samples=if(length(lcm_ids)) sum(pheno$SAMPID %in% lcm_ids) else NA_integer_,
               tpm_source=basename(design$source),tpm_md5=actual_md5)
}))
stopifnot(identical(calls$female$transcript_id,calls$male$transcript_id),
          identical(calls$female$transcript_id,calls$pooled$transcript_id),
          identical(calls$female$gene_id,calls$male$gene_id),
          identical(calls$female$gene_id,calls$pooled$gene_id))
female_tsp <- calls$female[classification=="TSp", .(transcript_id,gene_id,female_tissue=tissue_set)]
male_tsp <- calls$male[classification=="TSp", .(transcript_id,gene_id,male_tissue=tissue_set)]
tsp_comparison <- merge(female_tsp,male_tsp,by=c("transcript_id","gene_id"),all=TRUE)
tsp_comparison[, comparison:=fcase(
    is.na(female_tissue),"male_only", is.na(male_tissue),"female_only",
    female_tissue==male_tissue,"shared_same_tissue", default="shared_different_tissue"
)]
fwrite(audit,file.path(out,"2_run_verification.csv"))
fwrite(tsp_comparison,file.path(out,"2_female_male_TSp_comparison.csv"))
fwrite(tsp_comparison[,.N,by=comparison][order(comparison)],
       file.path(out,"2_female_male_TSp_counts.csv"))
print(audit)
print(tsp_comparison[,.N,by=comparison])
