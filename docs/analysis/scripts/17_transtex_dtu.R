# Usage: Rscript 17_transtex_dtu.R RUNS OUTPUT [extract|fit|fit-stabilized|stage|sensitivity]
library(data.table)
source(file.path(dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]))),"figure_theme.R"))
a <- commandArgs(TRUE)
runs <- a[1]; out <- a[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
network <- file.path(runs,"results/3_fig2_network_tf","all_tsp")
if (a[3]=="extract") {
    hits <- fread(file.path(network,"tf_hits_in_both_backends.csv"))
    pair <- fread(file.path(network,"netzoopy","network_candidate_pairs.csv"))[group=="Female only TSp"]
    edge <- fread(file.path(network,"netzoopy","lioness_differential_edges.csv"))
    target <- merge(hits[,.(tissue,TF)],pair,by="tissue",allow.cartesian=TRUE)
    target <- target[paste(tissue,TF,promoter) %chin% edge[,paste(tissue,TF,promoter)] &
                     paste(tissue,TF,sibling_promoter) %chin% edge[,paste(tissue,TF,promoter)]]
    fwrite(target,file.path(out,"dtu_target_pairs.csv"))
    stopifnot(nrow(target)==15L)
    # Read all transcript rows for the target genes to preserve the gene denominator.
    src <- Sys.glob(file.path(dirname(runs),"counts","*transcripts_expected_count.txt.gz"))
    stopifnot(length(src)==1)
    input <- gzfile(src,"rt"); output <- file(file.path(out,"dtu_expected_counts.tsv"),"wt")
    head <- readLines(input,1L); fields <- strsplit(head,"\t",fixed=TRUE)[[1]]
    stopifnot(identical(fields[1:2],c("transcript_id","gene_id")))
    samples <- unique(unlist(lapply(unique(target$tissue),function(t) fread(file.path(
        network,"netzoopy",paste0("lioness_",t,"_design.csv")))$SAMPID)))
    positions <- match(c(fields[1:2],samples),fields); stopifnot(!anyNA(positions))
    writeLines(paste(fields[positions],collapse="\t"),output)
    genes <- unique(target$gene_id)
    repeat {
        lines <- readLines(input,256L)
        if (!length(lines)) break
        ids <- sub("^[^\t]*\t([^\t]*).*","\\1",lines)
        selected <- lines[ids %chin% genes]
        if (length(selected)) writeLines(vapply(strsplit(selected,"\t",fixed=TRUE),
            function(row) paste(row[positions],collapse="\t"),character(1)),output)
    }
    close(input); close(output)
}
if (a[3] %in% c("fit","fit-stabilized","stage")) {
    library(DRIMSeq); library(stageR); library(ggplot2)
    bp <- BiocParallel::SerialParam()
    target <- fread(file.path(out,"dtu_target_pairs.csv"))
    raw <- fread(file.path(out,"dtu_expected_counts.tsv"))
    if (a[3]!="stage") {
    gene_tests <- tx_tests <- fractions <- list()
    for (site in unique(target$tissue)) {
        d <- fread(file.path(network,"netzoopy",paste0("lioness_",site,"_design.csv")))
        d[,sex:=factor(sex,levels=c("Male","Female"))]
        ids <- d$SAMPID
        counts <- raw[gene_id %chin% target[tissue==site,gene_id],c("gene_id","transcript_id",ids),with=FALSE]
        setnames(counts,"transcript_id","feature_id")
        counts[, (ids):=lapply(.SD,round),.SDcols=ids]
        # Retain features supported in at least the smaller sex group.
        n <- min(table(d$sex))
        dm <- dmDSdata(as.data.frame(counts),as.data.frame(d[,.(sample_id=SAMPID,sex,SMRIN,AGE)]))
        y <- as.matrix(counts[,..ids])
        for (g in unique(counts$gene_id)) {
            ix <- which(counts$gene_id==g)
            f <- sweep(y[ix,,drop=FALSE],2,colSums(y[ix,,drop=FALSE]),"/")
            z <- as.data.table(f); setnames(z,ids)
            z[,transcript_id:=counts$feature_id[ix]]
            z <- melt(z,id.vars="transcript_id",variable.name="sample",value.name="fraction")
            z[, `:=`(gene_id=g,tissue=site,sex=d$sex[match(sample,ids)])]
            fractions[[paste(site,g)]] <- z
        }
        dm <- dmFilter(dm,min_samps_gene_expr=n,min_gene_expr=10,
            min_samps_feature_expr=n,min_feature_expr=5,min_samps_feature_prop=n,min_feature_prop=.01)
        X <- model.matrix(~SMRIN+factor(AGE)+sex,d)
        set.seed(17)
        # Default DRIMSeq fit. The optional stabilized fit diagnoses
        # convergence sensitivity and is kept distinct from the primary results.
        if (a[3]=="fit-stabilized") {
            dm <- dmPrecision(dm,design=X,one_way=FALSE,coef_mode="optim",coef_tol=1e-7,add_uniform=TRUE,prec_subset=1,prec_moderation="none",prec_adjust=FALSE,BPPARAM=bp)
            dm <- dmFit(dm,design=X,one_way=FALSE,coef_mode="optim",coef_tol=1e-7,add_uniform=TRUE,BPPARAM=bp)
            dm <- dmTest(dm,coef="sexFemale",one_way=FALSE,coef_mode="optim",coef_tol=1e-7,BPPARAM=bp)
        } else {
            dm <- dmPrecision(dm,design=X)
            dm <- dmFit(dm,design=X)
            dm <- dmTest(dm,coef="sexFemale")
        }
        gene_tests[[site]] <- as.data.table(results(dm))[,tissue:=site]
        tx_tests[[site]] <- as.data.table(results(dm,level="feature"))[,tissue:=site]
    }
    genes <- rbindlist(gene_tests)
    tx <- rbindlist(tx_tests)
    } else {
        genes <- fread(file.path(out,"dtu_gene_tests.csv"))
        tx <- fread(file.path(out,"dtu_transcript_tests.csv"))
        tx[,c("stage_gene","stage_transcript"):=NULL]
    }
    # stageR uses a colon internally, so use a delimiter it will preserve.
    genes[,key:=paste(tissue,gene_id,sep="__")]
    tx[, `:=`(key=paste(tissue,gene_id,sep="__"),txkey=paste(tissue,feature_id,sep="__"))]
    pc <- matrix(ifelse(is.na(tx$pvalue) | (!is.na(tx$lr) & tx$lr<0),1,tx$pvalue),ncol=1,dimnames=list(tx$txkey,"sex"))
    ps <- setNames(ifelse(is.na(genes$pvalue) | (!is.na(genes$lr) & genes$lr<0),1,genes$pvalue),genes$key)
    st <- stageRTx(ps,pc,pScreenAdjusted=FALSE,
        tx2gene=as.data.frame(tx[,.(txkey,key)]))
    st <- stageWiseAdjustment(st,method="dtu",alpha=.05)
    adjusted <- as.data.table(getAdjustedPValues(st,order=FALSE,onlySignificantGenes=FALSE))
    setnames(adjusted,1:4,c("key","txkey","stage_gene","stage_transcript"))
    tx <- merge(tx,adjusted,by=c("key","txkey"),all.x=TRUE)
    fwrite(genes,file.path(out,"dtu_gene_tests.csv"))
    fwrite(tx,file.path(out,"dtu_transcript_tests.csv"))
    if (a[3]!="stage") {
    f <- rbindlist(fractions)
    meta <- unique(rbindlist(list(target[,.(tissue,gene_id,gene_symbol,transcript_id,role="TSp")],
        target[,.(tissue,gene_id,gene_symbol,transcript_id=sibling,role="Sibling")])))
    plot_data <- merge(f,meta,by=c("tissue","gene_id","transcript_id"))
    } else {
        plot_data <- fread(file.path(out,"dtu_sibling_fractions.csv"))
        plot_data[,stage_transcript:=NULL]
    }
    # Include confirmed additional isoforms from the same target genes.
    additional <- tx[stage_transcript<=.05 & !paste(tissue,feature_id) %in%
        plot_data[,paste(tissue,transcript_id)]]
    for (i in seq_len(nrow(additional))) {
        hit <- additional[i]
        design <- fread(file.path(network,"netzoopy",paste0("lioness_",hit$tissue,"_design.csv")))
        ids <- design$SAMPID
        g <- raw[gene_id==hit$gene_id]
        total <- colSums(round(as.matrix(g[,..ids])))
        value <- as.numeric(g[transcript_id==hit$feature_id,..ids])
        plot_data <- rbind(plot_data,data.table(tissue=hit$tissue,gene_id=hit$gene_id,
            transcript_id=hit$feature_id,sample=ids,fraction=round(value)/total,
            sex=design$sex,gene_symbol=target[gene_id==hit$gene_id,gene_symbol][1L],
            role="Other confirmed"))
    }
    plot_data <- merge(plot_data,tx[,.(tissue,gene_id,transcript_id=feature_id,stage_transcript)],
        by=c("tissue","gene_id","transcript_id"),all.x=TRUE)
    fwrite(plot_data,file.path(out,"dtu_sibling_fractions.csv"))
    effects <- plot_data[,.(mean_fraction=mean(fraction[is.finite(fraction)]),
        stage_transcript=stage_transcript[1L]),by=.(tissue,gene_symbol,transcript_id,role,sex)]
    wide <- dcast(effects,tissue+gene_symbol+transcript_id+role+stage_transcript~sex,value.var="mean_fraction")
    wide[,change_pp:=100*(Female-Male)]
    fwrite(wide,file.path(out,"dtu_sibling_effects.csv"))
    first <- wide[role=="TSp",.(tissue,gene_symbol,transcript_id,
        tsp_male=Male,tsp_female=Female,tsp_change_pp=change_pp,tsp_stage=stage_transcript)]
    second <- wide[role=="Sibling",.(tissue,gene_symbol,sibling=transcript_id,
        sibling_male=Male,sibling_female=Female,sibling_change_pp=change_pp,sibling_stage=stage_transcript)]
    switches <- merge(merge(unique(target[,.(tissue,TF,gene_symbol,transcript_id,sibling)]),first,
        by=c("tissue","gene_symbol","transcript_id"),all.x=TRUE),second,
        by=c("tissue","gene_symbol","sibling"),all.x=TRUE)
    switches[, `:=`(reciprocal_stageR=!is.na(tsp_stage) & !is.na(sibling_stage) &
        tsp_stage<=.05 & sibling_stage<=.05 & tsp_change_pp*sibling_change_pp<0,
        rank_reversal=(tsp_male-sibling_male)*(tsp_female-sibling_female)<0)]
    fwrite(switches,file.path(out,"dtu_sibling_switches.csv"))
    wide[,label:=paste(gene_symbol,role,sub("^ENST0+","",transcript_id))]
    fig <- ggplot(wide,aes(change_pp,reorder(label,change_pp),fill=role))+
        geom_vline(xintercept=0,colour="grey65")+geom_col(width=.65)+
        geom_point(data=wide[stage_transcript<=.05],shape=8,size=3.2)+
        facet_grid(tissue~.,scales="free_y",space="free_y")+
        scale_fill_manual(values=c(TSp="#327B87",Sibling="#B88AB0","Other confirmed"="#BC843B"))+
        labs(title="Usage shifts at PANDA-LIONESS target loci",
             subtitle="Stars indicate transcripts passing stageR at 5%.",
             x="Female minus male mean usage (percentage points)",y=NULL,fill=NULL)+
        tx_theme("minimal")+theme(legend.position="bottom",panel.grid.major.y=element_blank())
    ggsave(file.path(out,"dtu_sibling_usage.pdf"),fig,width=8,height=5,device=grDevices::pdf)
    ggsave(file.path(out,"dtu_sibling_usage.png"),fig,width=8,height=5,dpi=TX_DPI,bg="white")
}

if (a[3]=="sensitivity") {
    # Quasibinomial sensitivity analysis for the preselected sibling pairs.
    # Full-gene denominators retain all RSEM-estimated transcripts.
    raw <- fread(file.path(out,"dtu_expected_counts.tsv"))
    target <- fread(file.path(out,"dtu_target_pairs.csv"))
    detail <- rbindlist(lapply(unique(target$tissue),function(site) {
        design <- fread(file.path(network,"netzoopy",paste0("lioness_",site,"_design.csv")))
        design[,sex:=factor(sex,levels=c("Male","Female"))]
        ids <- design$SAMPID
        t <- unique(target[tissue==site,.(gene_id,gene_symbol,transcript_id,sibling)])
        t <- unique(melt(t,id.vars=c("gene_id","gene_symbol"),
            measure.vars=c("transcript_id","sibling"),variable.name="role",value.name="transcript_id"))
        rbindlist(lapply(seq_len(nrow(t)),function(i) {
            g <- raw[gene_id==t$gene_id[i]]
            totals <- colSums(as.matrix(g[,..ids]))
            feature <- as.numeric(g[transcript_id==t$transcript_id[i],..ids])
            d <- copy(design)[totals>0]
            d[, `:=`(used=feature[totals>0],total=totals[totals>0])]
            fit <- glm(used/total~SMRIN+factor(AGE)+sex,weights=total,
                data=d,family=quasibinomial())
            s <- summary(fit)$coefficients["sexFemale",]
            cbind(t[i],data.table(tissue=site,log_odds=s[1],se=s[2],p=s[4]))
        }))
    }))
    detail[,FDR:=p.adjust(p,"BH")]
    fwrite(detail,file.path(out,"dtu_quasibinomial_sensitivity.csv"))
}
