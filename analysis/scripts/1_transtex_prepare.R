# Usage: Rscript 1_transtex_prepare.R [GTEx root] [output directory]
library(data.table)
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)))
args <- commandArgs(TRUE)
root <- if (length(args)) args[1L] else dirname(dirname(dirname(script)))
out <- if (length(args)>1L) args[2L] else file.path(root,"runs","results/1_classification/rin7_sex_runs")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
setDTthreads(4L)
source <- Sys.glob(file.path(root,"tpm","*v11*transcripts_tpm.txt.gz"))
stopifnot(length(source)==1L)
con <- gzfile(source,"rt")
header <- strsplit(readLines(con,n=1L), "\t", fixed=TRUE)[[1L]]
stopifnot(identical(header[1:2],c("transcript_id","gene_id")), !anyDuplicated(header))
read_pheno <- function(sex, code) {
    d <- fread(file.path(root,"runs",sprintf("gtex_v11_pheno_tpm_matched_%s.csv", sex)))
    tpm <- file(file.path(root,"runs",sprintf("gtex_v11_transcript_tpm_%s.csv", sex)))
    split_header <- strsplit(readLines(tpm,n=1L), ",", fixed=TRUE)[[1L]]
    close(tpm)
    stopifnot(identical(d$SAMPID,split_header[-(1:2)]), all(d$SEX==code))
    d
}
pheno <- rbindlist(list(read_pheno("female",2L),read_pheno("male",1L)))
stopifnot(!anyDuplicated(pheno$SAMPID), all(pheno$SAMPID %in% header),
          all(is.finite(pheno$SMRIN)), all(pheno$SMRIN>=6))
pheno <- pheno[SMRIN >= 7]
stopifnot(all(nzchar(pheno$SMTS)), all(nzchar(pheno$SUBJID)))
counts <- pheno[,.(female=sum(SEX==2), male=sum(SEX==1)), by=SMTS][order(SMTS)]
counts[, `:=`(pooled=female+male, pooled_included=female+male>=50L,
               shared_included=female>=50L & male>=50L)]
fwrite(counts,file.path(out,"1_tissue_eligibility.csv"))
cohorts <- list(
    pooled=pheno[SMTS %in% counts[pooled_included==TRUE,SMTS]],
    female=pheno[SEX==2 & SMTS %in% counts[shared_included==TRUE,SMTS]],
    male=pheno[SEX==1 & SMTS %in% counts[shared_included==TRUE,SMTS]]
)
for (name in names(cohorts)) {
    d <- cohorts[[name]]
    setorder(d,SMTS,SAMPID)
    cohorts[[name]] <- d
    fwrite(d,file.path(out,paste0("1_",name,"_phenotype.csv")))
    message(name, ": ", nrow(d), " samples across ", uniqueN(d$SMTS), " tissues")
}
sample_ids <- unique(unlist(lapply(cohorts, `[[`, "SAMPID"),use.names=FALSE))
input_columns <- c(seq_len(2L),match(sample_ids,header))
stopifnot(!anyNA(input_columns))
tissue_columns <- lapply(cohorts,function(d) split(match(d$SAMPID,sample_ids),d$SMTS))
parse_block <- function(lines, cols) {
    fread(text=paste(lines,collapse="\n"),sep="\t",header=FALSE,
          select=cols, quote="",fill=FALSE, showProgress=FALSE)
}
saveRDS(list(source=normalizePath(source),header=header,cohorts=cohorts,
             tissue_columns=tissue_columns,input_columns=input_columns),
        file.path(out,"1_design.rds"))
blocks <- vector("list", 800L)
for (i in seq_along(blocks)) {
    lines <- readLines(con,n=512L)
    if (!length(lines)) break
    block <- parse_block(lines,input_columns)
    stopifnot(nrow(block)==length(lines), ncol(block)==length(input_columns))
    tpm <- as.matrix(block[,-(1:2)])
    stopifnot(is.numeric(tpm), !anyNA(tpm), !any(tpm<0), all(is.finite(tpm)))
    present <- tpm >= 0.5
    stats <- lapply(tissue_columns,function(groups) {
        list(probability=vapply(groups,function(j) rowMeans(present[,j,drop=FALSE]),numeric(nrow(tpm))),
             mean_tpm=vapply(groups,function(j) rowMeans(tpm[,j,drop=FALSE]),numeric(nrow(tpm))))
    })
    blocks[[i]] <- list(ids=block[,1:2],stats=stats)
    if (i %% 40L == 0L) message("Summarized ", i*512L," transcripts")
}
stopifnot(!length(readLines(con,n=1L)))
close(con)
blocks <- Filter(Negate(is.null),blocks)
ids <- rbindlist(lapply(blocks,`[[`,"ids"))
setnames(ids,c("transcript_id","gene_id"))
stopifnot(nrow(ids)==385659L, !anyDuplicated(ids$transcript_id))
for (name in names(cohorts)) {
    stats <- lapply(c("probability","mean_tpm"), function(metric) {
        do.call(rbind,lapply(blocks,function(block) block$stats[[name]][[metric]]))
    })
    names(stats) <- c("probability","mean_tpm")
    saveRDS(c(list(ids=ids),stats),file.path(out,paste0("1_",name,"_statistics.rds")),compress=FALSE)
}
message("Verified ",nrow(ids)," unique transcript rows")
