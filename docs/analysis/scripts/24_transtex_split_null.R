# Usage: Rscript 24_transtex_split_null.R RUNS prepare|score|summarize [REPLICATES=5] [SEED=2026]
#
# Split null for the sex comparison. In each replicate and shared tissue, donors are
# split at random into three equal-size groups of n = floor(min(n_male, n_female) / 2):
#   M1 and M2 : two disjoint male subsets          -> "same_sex" contrast (pure sampling noise)
#   F1        : a female subset                    -> "sex" contrast, M1 vs F1
# TransTEx is rerun on every group with the same code as the main analysis, so the
# fraction of transcripts called TSp in only one of two groups can be compared between
# the sex contrast and the same-sex contrast at identical sample size. If sex calls are
# real, the "sex" unique fraction should exceed the "same_sex" one.
#
# prepare   : draw the splits, stream the TPM matrix once, write 1_<run>_statistics.rds
#             (reads the GTEx TPM gz once, like 1_transtex_prepare.R; expect hours)
# score     : run 2_transtex_score.R on all split cohorts (one pass over the TPM gz)
# summarize : tables and figure in results/6_split_null
suppressPackageStartupMessages(library(data.table))
script_dir <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(script_dir,"figure_theme.R"))
args <- commandArgs(TRUE)
runs <- args[1]; mode <- args[2]
B <- if (length(args)>=3L) as.integer(args[3]) else 5L
seed <- if (length(args)>=4L) as.integer(args[4]) else 2026L
stopifnot(mode %in% c("prepare","score","summarize"), B>=1L)
base <- file.path(runs,"results/1_classification/rin7_sex_runs")
out <- file.path(runs,"results/6_split_null")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
cohort_names <- c("M1","M2","F1")
run_names <- as.vector(t(outer(sprintf("r%02d",seq_len(B)),cohort_names,paste,sep="_")))

if (mode=="prepare") {
    d0 <- readRDS(file.path(base,"1_design.rds"))
    shared <- names(d0$tissue_columns$female)
    stopifnot(identical(shared,names(d0$tissue_columns$male)))
    male <- d0$cohorts$male[SMTS %chin% shared]
    female <- d0$cohorts$female[SMTS %chin% shared]
    set.seed(seed)
    assign <- rbindlist(lapply(seq_len(B),function(r) rbindlist(lapply(shared,function(site) {
        # Draw one sample per donor per tissue before splitting donors.
        draw <- function(x) {
            x <- x[SMTS == site][sample.int(.N)]
            x[!duplicated(SUBJID), SAMPID]
        }
        m <- draw(male)
        f <- draw(female)
        n <- floor(min(length(m),length(f))/2)
        data.table(replicate=r,tissue=site,n_per_group=n,cohort=rep(cohort_names,each=n),
                   SAMPID=c(m[seq_len(n)],m[n+seq_len(n)],f[seq_len(n)]))
    }))))
    assign[,run:=sprintf("r%02d_%s",replicate,cohort)]
    stopifnot(!anyDuplicated(assign[,.(replicate,SAMPID,cohort)]))
    fwrite(assign,file.path(out,"split_assignments.csv"))
    header <- d0$header
    sample_ids <- unique(assign$SAMPID)
    input_columns <- c(1:2,match(sample_ids,header))
    stopifnot(!anyNA(input_columns))
    tissue_columns <- lapply(setNames(run_names,run_names),function(rn) {
        a <- assign[run==rn]
        split(match(a$SAMPID,sample_ids),factor(a$tissue,levels=shared))[shared]
    })
    cohorts <- lapply(setNames(run_names,run_names),function(rn) assign[run==rn])
    saveRDS(list(source=d0$source,header=header,cohorts=cohorts,tissue_columns=tissue_columns,
                 input_columns=input_columns),file.path(out,"1_design.rds"))

    N <- 385659L   # transcript rows in the GTEx v11 matrix, as asserted in 1_transtex_prepare.R
    alloc <- function() matrix(NA_real_,N,length(shared),dimnames=list(NULL,shared))
    probability <- lapply(setNames(run_names,run_names),function(.) alloc())
    mean_tpm <- lapply(setNames(run_names,run_names),function(.) alloc())
    ids <- list()
    con <- gzfile(d0$source,"rt")
    stopifnot(identical(strsplit(readLines(con,n=1L),"\t",fixed=TRUE)[[1L]],header))
    offset <- 0L
    repeat {
        lines <- readLines(con,n=512L)
        if (!length(lines)) break
        block <- fread(text=paste(lines,collapse="\n"),sep="\t",header=FALSE,select=input_columns,
                       quote="",fill=FALSE,showProgress=FALSE)
        stopifnot(nrow(block)==length(lines),ncol(block)==length(input_columns))
        tpm <- as.matrix(block[,-(1:2)])
        stopifnot(is.numeric(tpm),!anyNA(tpm),!any(tpm<0))
        present <- tpm>=0.5
        rows <- offset+seq_len(nrow(tpm))
        for (rn in run_names) {
            g <- tissue_columns[[rn]]
            for (site in shared) {
                j <- g[[site]]
                probability[[rn]][rows,site] <- rowMeans(present[,j,drop=FALSE])
                mean_tpm[[rn]][rows,site] <- rowMeans(tpm[,j,drop=FALSE])
            }
        }
        ids[[length(ids)+1L]] <- block[,1:2]
        offset <- offset+nrow(tpm)
        if ((length(ids) %% 40L)==0L) message("Summarized ",offset," transcripts")
    }
    close(con)
    stopifnot(offset==N)
    ids <- rbindlist(ids)
    setnames(ids,c("transcript_id","gene_id"))
    for (rn in run_names) {
        saveRDS(list(ids=ids,probability=probability[[rn]],mean_tpm=mean_tpm[[rn]]),
                file.path(out,paste0("1_",rn,"_statistics.rds")),compress=FALSE)
    }
    message("Prepared ",length(run_names)," split cohorts in ",out)
}

if (mode=="score") {
    status <- system2(file.path(R.home("bin"),"Rscript"),
                      shQuote(c(file.path(script_dir,"2_transtex_score.R"),out,run_names)))
    if (status!=0L) stop("Scoring the split cohorts failed")
}

if (mode=="summarize") {
    d0 <- readRDS(file.path(out,"1_design.rds"))
    shared <- names(d0$tissue_columns[[1L]])
    read_calls <- function(rn) {
        x <- fread(file.path(out,paste0("N_",rn,"_TSp.csv")),select=c("transcript_id","gene_id","tissue_set"))
        setnames(x,"tissue_set","tissue")
        x
    }
    contrasts <- list(same_sex=c("M1","M2"),sex=c("M1","F1"))
    by_tissue <- list(); unique_calls <- list()
    for (r in seq_len(B)) for (cn in names(contrasts)) {
        a <- read_calls(sprintf("r%02d_%s",r,contrasts[[cn]][1L]))
        b <- read_calls(sprintf("r%02d_%s",r,contrasts[[cn]][2L]))
        for (site in shared) {
            ta <- a[tissue==site]; tb <- b[tissue==site]
            both <- intersect(ta$transcript_id,tb$transcript_id)
            by_tissue[[length(by_tissue)+1L]] <- data.table(replicate=r,contrast=cn,tissue=site,
                n_A=nrow(ta),n_B=nrow(tb),shared=length(both),
                A_only=nrow(ta)-length(both),B_only=nrow(tb)-length(both))
            unique_calls[[length(unique_calls)+1L]] <- rbind(
                ta[!transcript_id %chin% both][,.(replicate=rep.int(r,.N),contrast=rep.int(cn,.N),side=rep.int("A_only",.N),tissue,transcript_id,gene_id)],
                tb[!transcript_id %chin% both][,.(replicate=rep.int(r,.N),contrast=rep.int(cn,.N),side=rep.int("B_only",.N),tissue,transcript_id,gene_id)],
                ta[transcript_id %chin% both][,.(replicate=rep.int(r,.N),contrast=rep.int(cn,.N),side=rep.int("shared",.N),tissue,transcript_id,gene_id)])
        }
    }
    bt <- rbindlist(by_tissue)
    bt[,unique_fraction:=ifelse(A_only+B_only+shared>0,(A_only+B_only)/(A_only+B_only+shared),NA_real_)]
    fwrite(bt,file.path(out,"split_null_by_tissue.csv"))
    fwrite(rbindlist(unique_calls),file.path(out,"null_tsp_calls.csv"))
    # null_tsp_calls.csv lists every TSp call with side A_only, B_only or shared. Contrast "sex" has
    # A = male (M1) and B = female (F1); "same_sex" has A = M1, B = M2.
    wide <- dcast(bt,replicate+tissue~contrast,value.var=c("unique_fraction","A_only","B_only","shared"))
    summary <- wide[,.(tsp_calls_same_sex=mean(shared_same_sex+A_only_same_sex+B_only_same_sex),
        tsp_calls_sex=mean(shared_sex+A_only_sex+B_only_sex),
        unique_fraction_same_sex=mean(unique_fraction_same_sex,na.rm=TRUE),
        unique_fraction_sex=mean(unique_fraction_sex,na.rm=TRUE),
        mean_excess=mean(unique_fraction_sex-unique_fraction_same_sex,na.rm=TRUE),
        replicates_sex_above_null=sum(unique_fraction_sex>unique_fraction_same_sex,na.rm=TRUE),
        replicates=.N),by=tissue][order(-mean_excess)]
    fwrite(summary,file.path(out,"split_null_summary.csv"))
    overall <- bt[,.(unique=sum(A_only+B_only),union=sum(A_only+B_only+shared)),by=.(replicate,contrast)]
    overall[,fraction:=unique/union]
    fwrite(overall,file.path(out,"split_null_overall.csv"))
    print(summary); print(overall[,.(mean_unique_fraction=mean(fraction)),by=contrast])

    pd <- summary[tsp_calls_sex>=20]
    fig <- ggplot(pd,aes(unique_fraction_same_sex,unique_fraction_sex,label=tissue))+
        geom_abline(slope=1,intercept=0,linetype=2,colour="grey55")+
        geom_point(size=3.4,colour="#486EA1")+geom_text(vjust=-0.8,size=TX_LAB*.85,check_overlap=TRUE)+
        labs(x="Unique TSp fraction, male vs male (null)",y="Unique TSp fraction, male vs female",
             title="Sex-unique calls versus sampling noise at equal n",
             caption="Points above the dashed line show more discordance than a same-sex split.")+
        tx_theme("minimal")
    ggsave(file.path(out,"split_null_scatter.pdf"),fig,width=8,height=6,device=grDevices::pdf)
    ggsave(file.path(out,"split_null_scatter.png"),fig,width=8,height=6,dpi=TX_DPI,bg="white")
}
