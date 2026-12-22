# Usage: Rscript 2_transtex_score.R [output directory] [cohort ...]
# Implements Surana et al. (2024), DOI 10.1093/bioinformatics/btae475.
# The package vignette supplies the 70% fraction. The paper supplies the
# classification thresholds and Supplementary Methods S1 supplies the strata.
suppressPackageStartupMessages({
    library(data.table)
    library(dplyr)
    library(tibble)
})
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)))
args <- commandArgs(TRUE)
out <- if (length(args)) args[1L] else file.path(dirname(dirname(script)), "results/1_classification/rin7_sex_runs")
setDTthreads(4L)
design <- readRDS(file.path(out,"1_design.rds"))
names_by_run <- c(pooled="1_pooled", female="2_female", male="2_male", pooled_shared="4_pooled_shared")
requested <- if (length(args)>1L) args[-1L] else c("pooled","female","male")
# Extra cohorts (for example the split-null runs from 24_transtex_split_null.R) are scored
# when their names exist in the design file; outputs are prefixed "N_".
extra <- setdiff(requested,names(names_by_run))
stopifnot(all(extra %in% names(design$tissue_columns)))
names_by_run <- c(names_by_run,setNames(paste0("N_",extra),extra))
stopifnot(all(requested %in% names(names_by_run)), !anyDuplicated(requested))
names_by_run <- names_by_run[requested]
set.seed(475L)
iterations <- 100L
fraction <- 0.70

# The package uses the last positive-slope inflection in the upper
# probability density. Restrict its search to the paper's reported range.
right_ip <- function(prob, range=c(0,1)) {
    d <- density(prob[prob>0.5])
    midpoints <- head(d$x,-1L) + diff(d$x)/2
    slope <- diff(d$y)/diff(d$x)
    candidates <- which(diff(sign(diff(slope)/diff(midpoints))) != 0)
    candidate <- midpoints[candidates[slope[candidates]>0]]
    in_range <- candidate[candidate>range[1L] & candidate<range[2L]]
    if (length(in_range)) return(round(tail(in_range,1L),2L))
    NA_real_
}
# Wilcoxon/Mann–Whitney rank sum expressed as the proportion of winning
# pairs, with tied pairs counting one-half. Tabulation preserves exact ties.
rank_effect <- function(ranks, focal, other, bins) {
    focal_counts <- tabulate(ranks[focal],bins)
    other_counts <- tabulate(ranks[other],bins)
    sum(focal_counts*(cumsum(other_counts)-other_counts/2)) /
        (length(focal)*length(other))
}
set.seed(41L)
test_prob <- c(rbeta(5000L,9,2),rbeta(4000L,2,9))
fixture <- as.data.frame(as.list(test_prob),optional=TRUE)
stopifnot(identical(right_ip(test_prob),
                    TransTEx::calculate_inflection_points(fixture)$value))
test_x <- c(0,0,1,2,3,3,7,9)
focal <- c(1L,4L,6L,8L)
other <- setdiff(seq_along(test_x),focal)
test_ranks <- match(test_x,sort(unique(test_x)))
stopifnot(isTRUE(all.equal(rank_effect(test_ranks,focal,other,max(test_ranks)),
          unname(wilcox.test(test_x[focal],test_x[other],exact=FALSE)$statistic)/16)))
fixture <- data.frame(sample=paste0("s",1:6), tissue=rep(c("A","B","C"),each=2),
                      ENST_test=c(4,4,1,1,2,2))
package_pi <- TransTEx::PI_matrix(fixture,iter=0.5)
package_fc <- TransTEx::fold_change_max_TSp(fixture)
stopifnot(all(package_pi$ENST_test==1), abs(package_fc["A","ENST_test"]-1)<1e-8)
message("Passed package PI, inflection and fold-change checks and base-R Wilcoxon check")
set.seed(475L)

make_calls <- function(run) {
    stats <- readRDS(file.path(out,paste0("1_",run,"_statistics.rds")))
    probability <- stats$probability
    means <- stats$mean_tpm
    groups <- design$tissue_columns[[run]]
    stopifnot(identical(colnames(probability),names(groups)),
              identical(dim(probability),dim(means)), all(probability>=0 & probability<=1))
    raw_right <- apply(probability,2L,right_ip,range=c(0.75,0.90))
    raw_left <- 1-apply(1-probability,2L,right_ip,range=c(0.75,0.90))
    # When no inflection is detectable inside the reported window, use the
    # paper's pooled 0.80 cutoff or its reflected 0.20 counterpart.
    right <- ifelse(is.na(raw_right),0.80,raw_right)
    left <- ifelse(is.na(raw_left),0.20,raw_left)
    fwrite(data.table(tissue=names(groups),samples=lengths(groups),right_ip=right,
                      left_ip=left,right_fallback=is.na(raw_right),left_fallback=is.na(raw_left)),
           file.path(out,paste0(names_by_run[[run]],"_inflection_points.csv")))
    above <- sweep(probability,2L,right,`>=`)
    k <- rowSums(above)
    calls <- copy(stats$ids)
    calls[, `:=`(tissues_above_right_ip=k,tissue_set=NA_character_,
                 classification=NA_character_,log2_fc_max=NA_real_,
                 empirical_p=NA_real_,observed_rank_effect=NA_real_, status=NA_character_)]
    null <- rowSums(sweep(probability,2L,left,`<`))==length(groups)
    calls[k==0 & null,`:=`(classification="Null",status="below_all_left_IP")]
    calls[k==0 & !null,`:=`(classification="Low",status="below_all_right_IP")]
    calls[k>length(groups)/2,`:=`(classification="Wide",status="above_right_IP_in_majority")]
    possible <- which(k>=1L & k<=length(groups)/2)
    sizes <- lengths(groups)
    membership <- vector("list",nrow(calls))
    for (i in possible) {
        focal <- which(above[i,])
        membership[[i]] <- focal
        numerator <- weighted.mean(means[i,focal],sizes[focal])
        denominator <- max(means[i,-focal])
        set(calls,i=i,j="log2_fc_max",value=log2(numerator/denominator))
        set(calls,i=i,j="tissue_set",value=paste(names(groups)[focal],collapse="; "))
    }
    calls[possible,status:="failed_FC_MAX"]
    testing <- possible[calls$log2_fc_max[possible]>=1]
    calls[testing,status:="awaiting_EMP_p"]
    message(run, ": ",length(testing)," transcripts meet PI and fold-change gates")
    draws <- lapply(groups,function(g) replicate(iterations,sample(g,round(fraction*length(g)))))
    list(calls=calls, membership=membership, groups=groups, draws=draws, testing=testing)
}
runs <- lapply(names(names_by_run),make_calls)
names(runs) <- names(names_by_run)
candidate <- sort(unique(unlist(lapply(runs,`[[`,"testing"))))
stopifnot(length(candidate)>0L)
is_candidate <- lapply(runs,function(run) seq_len(nrow(run$calls)) %in% run$testing)
message("Scoring ",length(candidate)," unique transcript rows across cohorts")

score_transcript <- function(tpm, row, run) {
    tissues <- run$membership[[row]]
    focal <- unlist(run$groups[tissues],use.names=FALSE)
    other <- unlist(run$groups[-tissues],use.names=FALSE)
    bins <- sort(unique(tpm[c(focal,other)]))
    ranks <- match(tpm,bins)
    obs <- rank_effect(ranks,focal,other,length(bins))
    # Pundir et al. section 3 centers the subsample effect at the full-sample
    # estimate and the observed effect at its null value (0.5). Effective
    # sample size normalizes focal/rest comparisons. Correct for sampling
    # 70% without replacement. This resolves the supplement's unspecified
    # scaling, since raw rank sums from different sample sizes cannot be used.
    if (obs<=0.5) return(c(effect=obs,p=1))
    if (obs==1) return(c(effect=obs,p=1/(iterations+1)))
    fo <- do.call(rbind,run$draws[tissues])
    ot <- do.call(rbind,run$draws[-tissues])
    effective_n <- function(n1,n2) n1*n2/(n1+n2)
    observed <- sqrt(effective_n(length(focal),length(other)))*(obs-0.5)
    subsample_scale <- sqrt(effective_n(nrow(fo),nrow(ot))/(1-fraction))
    effects <- vapply(seq_len(iterations),function(i)
        rank_effect(ranks,fo[,i],ot[,i],length(bins)),numeric(1L))
    r <- sum(subsample_scale*(effects-obs)>observed)
    c(effect=obs,p=(r+1)/(iterations+1))
}

# Keep one TPM block in memory and score only the transcripts passing both
# gates. Fork workers share the block and the fixed-seed sampling designs.
if ("mc.cores" %in% names(options())) cores <- getOption("mc.cores") else cores <- 4L
cores <- as.integer(Sys.getenv("TRANSTEX_CORES",cores))
stopifnot(cores>=1L)
con <- gzfile(design$source,"rt")
stopifnot(identical(strsplit(readLines(con,n=1L),"\t",fixed=TRUE)[[1L]],design$header))
offset <- scored <- 0L
for (block_no in seq_len(ceiling(nrow(runs[[1L]]$calls)/512L))) {
    lines <- readLines(con,n=512L)
    stopifnot(length(lines)>0L)
    rows <- seq_along(lines)+offset
    selected <- which(rows %in% candidate)
    if (length(selected)) {
        block <- fread(text=paste0(paste(lines[selected],collapse="\n"),"\n"),
                       sep="\t",header=FALSE,select=design$input_columns,quote="",showProgress=FALSE)
        ids <- rows[selected]
        stopifnot(identical(block[[1L]],runs[[1L]]$calls$transcript_id[ids]),
                  identical(block[[2L]],runs[[1L]]$calls$gene_id[ids]))
        values <- as.matrix(block[,-(1:2)])
        result <- parallel::mclapply(seq_along(ids), function(i) {
            lapply(names(runs),function(name) {
                if (is_candidate[[name]][ids[i]]) score_transcript(values[i,],ids[i],runs[[name]])
                else c(effect=NA_real_,p=NA_real_)
            })
        },mc.cores=cores)
        stopifnot(!any(vapply(result,inherits,logical(1L),"try-error")))
        for (j in seq_along(runs)) {
            values <- do.call(rbind,lapply(result,`[[`,j))
            set(runs[[j]]$calls,i=ids,j="observed_rank_effect",value=values[,1L])
            set(runs[[j]]$calls,i=ids,j="empirical_p",value=values[,2L])
        }
        scored <- scored+length(selected)
    }
    offset <- offset+length(lines)
    if (block_no %% 40L==0L) message("Scored ",scored," of ",length(candidate)," candidate rows")
}
stopifnot(!length(readLines(con,n=1L)),offset==nrow(runs[[1L]]$calls),scored==length(candidate))
close(con)
summary <- rbindlist(lapply(names(runs),function(name) {
    calls <- runs[[name]]$calls
    stopifnot(all(is.finite(calls$empirical_p[runs[[name]]$testing])))
    calls[status=="awaiting_EMP_p",status:=ifelse(empirical_p<=0.05,"confirmed","failed_EMP_p")]
    calls[status=="confirmed",classification:=ifelse(tissues_above_right_ip==1L,"TSp","TEn")]
    calls[status %in% c("failed_FC_MAX","failed_EMP_p"),classification:="Low"]
    stopifnot(!anyNA(calls$classification), !anyNA(calls$status), !anyDuplicated(calls$transcript_id),
              all(calls[classification %in% c("TSp","TEn"),log2_fc_max>=1 & empirical_p<=0.05]))
    fwrite(calls,file.path(out,paste0(names_by_run[[name]],"_transtex.csv")))
    fwrite(calls[classification=="TSp"],file.path(out,paste0(names_by_run[[name]],"_TSp.csv")))
    calls[,.(cohort=name,transcripts=.N),by=classification]
}))
fwrite(summary,file.path(out,if (identical(requested,"pooled_shared")) "4_pooled_shared_class_counts.csv" else "2_class_counts.csv"))
writeLines(c(capture.output(packageDescription("TransTEx")),capture.output(sessionInfo())),
           file.path(out,if (identical(requested,"pooled_shared")) "4_R_session_info.txt" else "2_R_session_info.txt"))
print(summary)
