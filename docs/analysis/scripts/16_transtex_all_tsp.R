# Usage: Rscript 16_transtex_all_tsp.R NETZOOPY_RESULTS PANDAR_RESULTS OUTPUT
# A TSp call in either sex is eligible. Compare shared and sex-unique
# strata using the same TF at both promoters of each sibling pair.
library(data.table)
source(file.path(dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]))),"figure_theme.R"))
library(limma)
library(ggplot2)
args <- commandArgs(TRUE)
out <- args[3]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
groups <- c("Shared TSp","Male only TSp","Female only TSp")

summarize <- function(folder) {
    pairs <- fread(file.path(folder,"network_candidate_pairs.csv"))
    tested <- list()
    coverage <- list()
    for (site in unique(pairs$tissue)) {
        design <- fread(file.path(folder,paste0("lioness_",site,"_design.csv")))
        weights <- fread(cmd=paste("gzip -dc",shQuote(file.path(folder,
            paste0("lioness_",site,"_sample_edge_weights.csv.gz")))))
        cohort <- pairs[tissue==site]
        key <- weights[,.(TF,promoter,row=.I)]
        common <- merge(merge(cohort,key,by="promoter"),key[,.(TF,sibling_promoter=promoter,sib_row=row)],
                        by=c("TF","sibling_promoter"))
        valid <- unique(common[,.(group,transcript_id)])
        coverage[[site]] <- data.table(tissue=site,group=groups,donors=nrow(design),
            selected=vapply(groups,function(g) sum(cohort$group==g),integer(1)),
            modeled=vapply(groups,function(g) sum(valid$group==g),integer(1)))
        ids <- design$SAMPID
        w <- as.matrix(weights[,..ids])
        y <- w[common$row,,drop=FALSE]-w[common$sib_row,,drop=FALSE]
        design[,sex:=factor(sex,levels=c("Male","Female"))]
        X <- model.matrix(~sex+SMRIN+factor(AGE),design)
        by_tf <- split(seq_len(nrow(common)),common$TF)
        tested[[site]] <- rbindlist(lapply(names(by_tf),function(tf) {
            i <- by_tf[[tf]]
            rows <- split(i,common$group[i])
            rows <- rows[lengths(rows)>=2L]
            if (!length(rows)) return(NULL)
            avg <- lapply(rows,function(j) colMeans(y[j,,drop=FALSE]))
            compared <- setdiff(names(avg),"Shared TSp")
            if ("Shared TSp" %in% names(avg)) {
                for (g in compared) avg[[paste(g,"vs shared")]] <- avg[[g]]-avg[["Shared TSp"]]
            }
            model <- lmFit(do.call(rbind,avg),X)
            est <- model$coefficients[,2]
            se <- model$stdev.unscaled[,2]*model$sigma
            data.table(tissue=site,TF=tf,contrast=names(avg),
                loci=unname(lengths(rows)[sub(" vs shared$","",names(avg))]),
                shared_loci=length(rows[["Shared TSp"]]),delta=est,
                lower=est-qt(.975,model$df.residual)*se,upper=est+qt(.975,model$df.residual)*se,
                p=2*pt(-abs(est/se),model$df.residual))
        }))
    }
    tests <- rbindlist(tested)
    # Correct across the complete set of tissue, TF and stratum tests.
    tests[,FDR:=p.adjust(p,"BH")]
    list(tests=tests,coverage=rbindlist(coverage))
}
a <- summarize(args[1])
b <- summarize(args[2])
fwrite(a$coverage,file.path(out,"tissue_locus_coverage.csv"))
fwrite(a$tests,file.path(out,"netzoopy_tf_tests.csv"))
fwrite(b$tests,file.path(out,"pandaR_tf_tests.csv"))
comparison <- merge(a$tests,b$tests,by=c("tissue","TF","contrast"),
    suffixes=c("_netZooPy","_pandaR"))
fwrite(comparison,file.path(out,"matched_tf_tests.csv"))
fwrite(comparison[FDR_netZooPy<=.05 & FDR_pandaR<=.05 &
    sign(delta_netZooPy)==sign(delta_pandaR)][order(FDR_netZooPy,p_netZooPy)],
    file.path(out,"tf_hits_in_both_backends.csv"))
# Show significant netZooPy results, or an explicit empty result with the test count.
hits <- a$tests[FDR<=.05][order(FDR,p)]
if (nrow(hits)) {
    show <- head(hits,20L)
    show[,label:=factor(paste(tissue,TF,contrast,sep=" | "),
        levels=rev(paste(tissue,TF,contrast,sep=" | ")))]
    fig <- ggplot(show,aes(delta,label))+
        geom_vline(xintercept=0,linetype=2,colour="#A1ACB8")+
        geom_segment(aes(x=lower,xend=upper,yend=label),colour="#327B87")+
        geom_point(colour="#327B87")+
        labs(x="Female minus male LIONESS targeting contrast",y=NULL)+tx_theme("minimal")
} else {
    fig <- ggplot()+annotate("text",x=0,y=0,label=sprintf(
        "0 of %s TF contrasts passed 5%% FDR",scales::comma(nrow(a$tests))))+tx_theme("void")
}
fig <- fig+labs(title="TF targeting across shared and sex-unique TSp calls",
    subtitle="netZooPy PANDA-LIONESS | BH correction across all tested contrasts")
height <- max(2.5,min(8,.27*nrow(hits)+1.6))
ggsave(file.path(out,"all_tsp_tf_targeting.pdf"),fig,width=8,height=height,device=grDevices::pdf)
ggsave(file.path(out,"all_tsp_tf_targeting.png"),fig,width=8,height=height,dpi=TX_DPI,bg="white")
