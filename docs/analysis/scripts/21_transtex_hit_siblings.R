# Usage: Rscript 21_transtex_hit_siblings.R RUNS TARGET_COUNTS_TSV OUTPUT [AUTOSOMAL_SCREEN]
library(data.table)
source(file.path(dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]))),"figure_theme.R"))
library(ggplot2)
a <- commandArgs(TRUE)
runs <- a[1]; out <- a[3]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
fig <- file.path(runs,"results/3_fig2_network_tf")
autosomal <- length(a)>=4L
ed <- if (autosomal) a[4] else file.path(runs,"results/4_usage_edger/sex_only_all_tsp")
hits <- if (autosomal) fread(file.path(ed,"significant_tsp_usage.csv")) else
    fread(file.path(fig,"figure2e_edger_annotated_hits.csv"))
if (autosomal) {
    annotation <- readRDS(file.path(runs,"TransTEx_GTEx_v11_transcripts_flat.rds"))
    ix <- match(hits$transcript_id,annotation$transcript_id)
    stopifnot(!anyNA(ix),all(hits$gene_id==annotation$gene_id[ix]))
    hits[,gene_symbol:=annotation$gene_symbol[ix]]
    rm(annotation)
}
tests <- fread(file.path(ed,"all_eligible_sibling_tests.csv"))
design <- fread(file.path(ed,"sample_design.csv"))
result <- rbindlist(lapply(unique(hits$tissue),function(site) {
    p <- design[SMTS==site]
    ids <- p$SAMPID
    anchors <- hits[tissue==site]
    rows <- fread(a[2],select=c("transcript_id","gene_id",ids))[gene_id %chin% anchors$gene_id]
    y <- t(rowsum(t(as.matrix(rows[,..ids])),p$SUBJID,reorder=FALSE))
    sex <- p$sex[match(colnames(y),p$SUBJID)]
    totals <- rowsum(y,rows$gene_id)
    denominator <- totals[match(rows$gene_id,rownames(totals)),,drop=FALSE]
    fraction <- y/denominator
    fraction[!is.finite(fraction)] <- NA_real_
    rows <- rows[,.(gene_id,transcript_id)]
    rows[, `:=`(male=rowMeans(fraction[,sex=="Male",drop=FALSE],na.rm=TRUE),
        female=rowMeans(fraction[,sex=="Female",drop=FALSE],na.rm=TRUE))]
    rows[, `:=`(change_pp=100*(female-male),
        male_nonzero_donors=rowSums(is.finite(fraction[,sex=="Male",drop=FALSE])),
        female_nonzero_donors=rowSums(is.finite(fraction[,sex=="Female",drop=FALSE])))]
    rbindlist(lapply(seq_len(nrow(anchors)),function(i) {
        h <- anchors[i]
        x <- rows[transcript_id==h$transcript_id]
        stopifnot(nrow(x)==1L)
        siblings <- copy(rows[gene_id==h$gene_id & transcript_id!=h$transcript_id])
        setnames(siblings,"transcript_id","sibling")
        siblings[, `:=`(tissue=site,gene_symbol=h$gene_symbol,anchor=h$transcript_id,
            anchor_male=x$male,anchor_female=x$female,anchor_change_pp=x$change_pp,
            anchor_TSp_FDR=h$TSp_FDR,anchor_logFC=h$logFC)]
        siblings
    }))
}))
result <- merge(result,tests[,.(tissue,gene_id,sibling=transcript_id,
    sibling_logFC=logFC,sibling_FDR=sibling_family_FDR)],
    by=c("tissue","gene_id","sibling"),all.x=TRUE)
result[, `:=`(opposite_usage=anchor_change_pp*change_pp<0,
    rank_reversal=(anchor_male-male)*(anchor_female-female)<0)]
result[, reciprocal_supported:=!is.na(sibling_FDR) & sibling_FDR<=.05 & opposite_usage &
    anchor_logFC*sibling_logFC<0]

# Query target membership across all fitted panels. Distinguish exact
# nominated isoforms from gene-level and modeled-promoter overlap.
dirs <- file.path(fig,c(".","network_additional_tissues","all_tsp/netzoopy"))
pairs <- unique(rbindlist(lapply(dirs,function(d) fread(file.path(d,"network_candidate_pairs.csv"),
    select=c("tissue","gene_id","transcript_id","sibling","promoter","sibling_promoter","role")))))
edges <- unique(rbindlist(lapply(dirs,function(d) fread(file.path(d,"lioness_differential_edges.csv"),
    select=c("tissue","TF","promoter")))))
members <- unique(rbindlist(lapply(dirs,function(d) fread(file.path(d,"network_promoter_members.csv"),
    select=c("transcript_id","promoter")))))
modeled <- merge(edges,members,by="promoter",allow.cartesian=TRUE)
hit_tf <- fread(file.path(fig,"all_tsp","tf_hits_in_both_backends.csv"))[,.(tissue,TF)]
sig <- merge(hit_tf,modeled,by=c("tissue","TF"),allow.cartesian=TRUE)
result[, `:=`(network_gene_same_tissue=paste(tissue,gene_id) %in% pairs[,paste(tissue,gene_id)],
    anchor_nominated=paste(tissue,anchor) %in% pairs[,c(paste(tissue,transcript_id),paste(tissue,sibling))],
    sibling_nominated=paste(tissue,sibling) %in% pairs[,c(paste(tissue,transcript_id),paste(tissue,sibling))],
    anchor_modeled=paste(tissue,anchor) %in% modeled[,paste(tissue,transcript_id)],
    sibling_modeled=paste(tissue,sibling) %in% modeled[,paste(tissue,transcript_id)],
    anchor_significant_tf_promoter=paste(tissue,anchor) %in% sig[,paste(tissue,transcript_id)],
    sibling_significant_tf_promoter=paste(tissue,sibling) %in% sig[,paste(tissue,transcript_id)])]
summary <- result[,.(siblings=.N,male_nonzero_donors=male_nonzero_donors[1L],
     female_nonzero_donors=female_nonzero_donors[1L],rank_reversals=sum(rank_reversal,na.rm=TRUE),
     reciprocal_supported=sum(reciprocal_supported,na.rm=TRUE),
     supported_rank_reversals=sum(reciprocal_supported & rank_reversal,na.rm=TRUE),
     network_gene_same_tissue=any(network_gene_same_tissue),anchor_nominated=any(anchor_nominated),
     sibling_nominated=any(sibling_nominated),anchor_modeled=any(anchor_modeled),
     sibling_modeled=any(sibling_modeled),anchor_significant_tf_promoter=any(anchor_significant_tf_promoter)),
     by=.(tissue,gene_symbol,anchor)]
fwrite(result,file.path(out,"edger_hit_sibling_pairs.csv"))
fwrite(summary,file.path(out,"edger_hit_sibling_summary.csv"))

# Plot one sibling per hit, prioritizing statistically supported switches,
# then observed rank reversals and the largest opposite-direction shift.
result[, opposite_size:=ifelse(opposite_usage,abs(change_pp),0)]
show <- result[order(-reciprocal_supported,-rank_reversal,-opposite_size,-abs(change_pp)),
    .SD[1L],by=.(tissue,anchor)]
show[,label:=paste(tissue,gene_symbol,anchor,sep=" | ")]
show[, evidence:=fcase(reciprocal_supported & rank_reversal,"Supported rank reversal",
    reciprocal_supported,"Supported reciprocal shift",rank_reversal,"Observed rank reversal",
    default="Other sibling")]
fwrite(show,file.path(out,"edger_hit_siblings_plotted.csv"))
long <- melt(show[,.(label,evidence,Anchor=anchor_change_pp,Sibling=change_pp)],
    id.vars=c("label","evidence"),variable.name="isoform",value.name="change")
plot <- ggplot(long,aes(change,reorder(label,change),colour=isoform))+
    geom_vline(xintercept=0,linetype=2,colour="grey65")+
    geom_line(aes(group=label),colour="grey75",na.rm=TRUE)+geom_point(aes(shape=evidence),size=3.6)+
    scale_colour_manual(values=c(Anchor="#327B87",Sibling="#996180"))+
    labs(title=if (autosomal) "Sibling isoform usage at autosomal edgeR TSp hits" else "Sibling isoform usage at the 15 edgeR TSp hits",
         x="Female minus male mean usage (percentage points)",y=NULL,colour=NULL,shape=NULL)+
    tx_theme("minimal")+theme(legend.position="bottom",legend.box="vertical")
ggsave(file.path(out,"edger_hit_sibling_usage.pdf"),plot,width=8,height=5,device=grDevices::pdf)
ggsave(file.path(out,"edger_hit_sibling_usage.png"),plot,width=8,height=5,dpi=TX_DPI,bg="white")
