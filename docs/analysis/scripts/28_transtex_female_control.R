# Complement the saved F1 split with an equally sized disjoint female group.
# Rscript 28_transtex_female_control.R RUNS prepare|score [5] [2026]
suppressPackageStartupMessages(library(data.table))
script_dir <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(script_dir,"figure_theme.R"))
args <- commandArgs(TRUE)
runs <- args[1]; mode <- args[2]
B <- if (length(args)>=3L) as.integer(args[3]) else 5L
seed <- if (length(args)>=4L) as.integer(args[4]) else 2026L
stopifnot(mode %in% c("prepare","score"), B>=1L)
base <- file.path(runs,"results/1_classification/rin7_sex_runs")
out <- file.path(runs,"results/6_split_null_female")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
cohort_names <- "F2"
run_names <- as.vector(t(outer(sprintf("r%02d",seq_len(B)),cohort_names,paste,sep="_")))

if (mode=="prepare") {
    d0 <- readRDS(file.path(base,"1_design.rds"))
    shared <- names(d0$tissue_columns$female)
    stopifnot(identical(shared,names(d0$tissue_columns$male)))
    male <- d0$cohorts$male[SMTS %chin% shared]
    female <- d0$cohorts$female[SMTS %chin% shared]
    original <- fread(file.path(runs,"results/6_split_null/split_assignments.csv"))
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
        # Replay the original random draws and verify F1 before using the next n.
        stopifnot(identical(f[seq_len(n)],original[replicate==r & tissue==site & cohort=="F1",SAMPID]))
        data.table(replicate=r,tissue=site,n_per_group=n,cohort="F2",SAMPID=f[n+seq_len(n)])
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

