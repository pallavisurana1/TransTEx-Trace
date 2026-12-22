# Usage: Rscript 20_transtex_sex_only_edger.R RUNS OUTPUT prepare|fit
library(data.table)
source(file.path(dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]))),"figure_theme.R"))
args <- commandArgs(TRUE)
runs <- args[1]; out <- args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(args[3]=="prepare") {
    eligibility <- fread(file.path(runs,"results/1_classification/rin7_sex_runs","1_tissue_eligibility.csv"))
    sites <- eligibility[shared_included==TRUE,SMTS]
    # Read the complete RIN-filtered phenotype rather than the network subset.
    p <- fread(file.path(runs,"results/1_classification/five_class","4_pooled_shared_phenotype.csv"),
        select=c("SAMPID","SUBJID","SMRIN","SMTS","SEX"))
    p <- p[SMTS %chin% sites & SMRIN>=7 & SEX %in% 1:2]
    p[,sex:=ifelse(SEX==2,"Female","Male")]
    stopifnot(!anyDuplicated(p$SAMPID),setequal(p$SMTS,sites))
    fwrite(p,file.path(out,"sample_design.csv"))
    writeLines(p$SAMPID,file.path(out,"samples.txt"))
    runs_dir <- file.path(runs,"results/1_classification/five_class")
    calls <- rbindlist(lapply(c("male","female"),function(s)
        fread(file.path(runs_dir,paste0("2_",s,"_five_class.csv")),
        select=c("gene_id","transcript_id","classification","tissue_set"))[
        classification=="TSp" & tissue_set %chin% sites,.(gene_id,transcript_id,tissue=tissue_set,call=s)]))
    candidates <- dcast(calls,tissue+gene_id+transcript_id~call,fun.aggregate=length,value.var="call")
    candidates[,group:=fcase(male>0 & female>0,"Shared",male>0,"Male only",default="Female only")]
    fwrite(candidates,file.path(out,"tsp_screen_targets.csv"))
    writeLines(unique(candidates$gene_id),file.path(out,"genes.txt"))
}
if(args[3]=="fit") {
    library(edgeR)
    library(ggplot2)
    p <- fread(file.path(out,"sample_design.csv"))
    targets <- fread(file.path(out,"tsp_screen_targets.csv"))
    lib <- fread(file.path(out,"library_sizes.tsv"))
    tx <- genes <- coverage <- list()
    for(site in unique(targets$tissue)) {
        message("Fitting ",site)
        d <- p[SMTS==site]
        d[,sex:=factor(sex,levels=c("Male","Female"))]
        ids <- d$SAMPID
        norm <- lib$library_size[match(ids,lib$SAMPID)]
        stopifnot(all(is.finite(norm)),all(norm>0))

        t <- targets[tissue==site]
        x <- fread(file.path(out,"target_counts.tsv"),select=c("transcript_id","gene_id",ids))[
            gene_id %chin% t$gene_id]
        feature <- x[,.(gene_id,transcript_id)]
        stopifnot(!anyDuplicated(feature$transcript_id),setequal(feature$gene_id,t$gene_id))
        y <- as.matrix(x[,..ids])
        rownames(y) <- feature$transcript_id
        # All eligible samples contribute. Sum counts and library sizes
        # within donor and tissue so repeat specimens are not independent.
        donor <- unique(d[,.(SUBJID,sex)])
        stopifnot(!anyDuplicated(donor$SUBJID))
        y <- round(t(rowsum(t(y),d$SUBJID,reorder=FALSE)))
        size <- rowsum(matrix(norm,ncol=1),d$SUBJID,reorder=FALSE)
        stopifnot(identical(colnames(y),donor$SUBJID),identical(rownames(size),donor$SUBJID))
        X <- model.matrix(~sex,donor)
        stopifnot(identical(colnames(X),c("(Intercept)","sexFemale")))
        z <- DGEList(y,genes=as.data.frame(feature),lib.size=as.numeric(size))
        keep <- filterByExpr(z,design=X)
        keep <- keep & feature$gene_id %chin% feature[keep,.N,by=gene_id][N>=2,gene_id]
        coverage[[site]] <- data.table(tissue=site,male=sum(d$sex=="Male"),female=sum(d$sex=="Female"),
            donors=nrow(donor),male_donors=sum(donor$sex=="Male"),female_donors=sum(donor$sex=="Female"),tsp_candidates=nrow(t),
            tsp_tested=sum(t$transcript_id %chin% feature$transcript_id[keep]))
        if (!any(keep)) next
        z <- z[keep,,keep.lib.sizes=TRUE]
        z <- estimateDisp(z,X,robust=TRUE)
        fit <- glmQLFit(z,X,robust=TRUE,legacy=TRUE)
        test <- diffSpliceDGE(fit,coef="sexFemale",geneid="gene_id",
            exonid="transcript_id",verbose=FALSE)
        tx[[site]] <- as.data.table(topSpliceDGE(test,test="exon",number=Inf))[,tissue:=site]
        genes[[site]] <- as.data.table(topSpliceDGE(test,test="Simes",number=Inf))[,tissue:=site]
    }
    all <- rbindlist(tx); gene <- rbindlist(genes)
    all[,sibling_family_FDR:=p.adjust(P.Value,"BH")]
    gene[,gene_FDR:=p.adjust(P.Value,"BH")]
    screen <- merge(targets,all[,.(tissue,gene_id,transcript_id,logFC,P.Value,sibling_family_FDR)],
        by=c("tissue","gene_id","transcript_id"),all.x=TRUE)
    # Primary correction includes every tested tissue-by-TSp contrast.
    screen[,TSp_FDR:=p.adjust(P.Value,"BH")]
    fwrite(all[,! "FDR"],file.path(out,"all_eligible_sibling_tests.csv"))
    fwrite(gene[,! "FDR"],file.path(out,"gene_usage_tests.csv"))
    fwrite(screen,file.path(out,"tsp_usage_tests.csv"))
    fwrite(rbindlist(coverage),file.path(out,"tissue_sample_coverage.csv"))
    hits <- screen[TSp_FDR<=.05][order(TSp_FDR,P.Value)]
    fwrite(hits,file.path(out,"significant_tsp_usage.csv"))
    tab <- screen[,.(tested=sum(!is.na(P.Value)),hits=sum(TSp_FDR<=.05,na.rm=TRUE)),by=.(tissue,group)]
    fwrite(tab,file.path(out,"tsp_usage_summary.csv"))
    top <- head(hits,20)
    if(nrow(top)) {
        top[,label:=paste(tissue,transcript_id,sep=" | ")]
        fig <- ggplot(top,aes(logFC,reorder(label,logFC),colour=group))+
            geom_vline(xintercept=0,colour="grey65")+geom_point(size=3.2)+
            labs(x="Female versus male relative log2 fold change",y=NULL,colour=NULL)
    } else {
        fig <- ggplot()+annotate("text",x=0,y=0,label="No TSp contrasts passed 5% BH FDR")+
            scale_x_continuous(breaks=NULL)+scale_y_continuous(breaks=NULL)+labs(x=NULL,y=NULL)
    }
    fig <- fig+labs(title="Sex differences in TSp transcript usage",
        subtitle="Sex-only edgeR model | RIN >= 7 | up to 20 leading FDR hits")+
        tx_theme("minimal")+theme(legend.position="bottom")
    height <- max(3,2+.20*nrow(top))
    ggsave(file.path(out,"tsp_usage.pdf"),fig,width=8,height=height,device=grDevices::pdf)
    ggsave(file.path(out,"tsp_usage.png"),fig,width=8,height=height,dpi=TX_DPI,bg="white")
}
