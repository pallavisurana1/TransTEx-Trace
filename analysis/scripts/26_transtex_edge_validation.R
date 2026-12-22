# Usage: Rscript 26_transtex_edge_validation.R RUNS OUTPUT DB_DIR [PEAKS_BED] [WINDOW_BP=1000] [PERMUTATIONS=500]
#
# Checks the PANDA-LIONESS edges (18-tissue netZooPy run) against external TF resources.
#
# Part A (gene level, TRRUST / KnockTF / hTFtarget): within each TF, do edges to known targets have a
#   higher pooled network score than the TF's other edges? Reported as the mean per-TF AUROC with a
#   within-TF label-permutation P value. Also: are sex-differential edges (nominal P < 0.05) enriched
#   for known targets?
# Part B (ENST TSS level, needs PEAKS_BED): for each sibling pair, a TF peak within +/- WINDOW_BP of the
#   exact TSS of one promoter but not the other. Does the network score favour the supported promoter?
#   Only pairs whose TSSs are more than 2 x WINDOW_BP apart are used, so one peak cannot cover both.
#
# Important: every edge in the network table already has ENCODE binding support (it is the prior), so
# ChIP evidence that overlaps ENCODE is partly circular. KnockTF and TRRUST are functional and
# independent. For Part B use peaks that are not ENCODE (hTFtarget-only, ReMap, ChIP-Atlas), or read the
# result as consistency, not validation. PEAKS_BED: chrom, start, end, TF[, tissue]; tissue is ignored.
suppressPackageStartupMessages(library(data.table))
script_dir <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(script_dir,"figure_theme.R"))
source(file.path(script_dir,"tf_db_helpers.R"))
args <- commandArgs(TRUE)
runs <- args[1]; out <- args[2]; db_dir <- args[3]
peaks_file <- if (length(args)>=4L && nzchar(args[4L]) && args[4L]!="none") args[4L] else NA_character_
W <- if (length(args)>=5L) as.integer(args[5L]) else 1000L
B <- if (length(args)>=6L) as.integer(args[6L]) else 500L
dir.create(out,recursive=TRUE,showWarnings=FALSE)
net <- file.path(runs,"results/3_fig2_network_tf/all_tsp/netzoopy")
set.seed(2026L)

edges <- fread(file.path(net,"lioness_differential_edges.csv"))
edges[,TF:=toupper(TF)]
edges <- unique(edges,by=c("TF","promoter","tissue"))
members <- fread(file.path(net,"network_promoter_members.csv"))
prom <- unique(members[,.(promoter,symbol=toupper(gene_symbol),chrom,strand,tss=as.integer(tss))],by="promoter")
edges <- merge(edges,prom[,.(promoter,symbol)],by="promoter")
db <- load_tf_databases(db_dir)

auc <- function(score,hit) {
  n1 <- sum(hit); n0 <- sum(!hit)
  if (n1<3L || n0<3L) return(NA_real_)
  r <- rank(score)
  (sum(r[hit])-n1*(n1+1)/2)/(n1*n0)
}

## Part A: gene-level validation ---------------------------------------------------------------
gene_rows <- list(); diff_rows <- list(); auc_by_tf <- list()
for (s in unique(db$source)) {
  keys <- unique(db[source==s,paste(TF,target)])
  e <- copy(edges)
  e[,hit:=paste(TF,symbol) %chin% keys]
  # Give each TF–gene label one vote across all sibling promoters and tissues.
  genes <- e[, .(pooled_score=mean(pooled_score), hit=first(hit)), by=.(TF,symbol)]
  per_tf <- genes[,.(auc=auc(pooled_score,hit),n=.N,n_hit=sum(hit)),by=TF][!is.na(auc)]
  if (!nrow(per_tf)) { message(s,": no TF has >= 3 known and >= 3 other edges; skipped"); next }
  observed <- mean(per_tf$auc)
  usable <- per_tf$TF
  null_mean <- replicate(B,{
    e2 <- genes[TF %chin% usable]
    e2[,hit_perm:=sample(hit),by=TF]
    mean(e2[,auc(pooled_score,hit_perm),by=TF]$V1,na.rm=TRUE)
  })
  gene_rows[[length(gene_rows)+1L]] <- data.table(source=s,scope="all tissues",tfs_tested=nrow(per_tf),
    edges=nrow(e),edges_known_target=sum(e$hit),mean_auroc=observed,median_auroc=median(per_tf$auc),
    perm_mean_auroc=mean(null_mean),perm_p=(1+sum(null_mean>=observed))/(B+1))
  auc_by_tf[[s]] <- per_tf[,source:=s]
  by_site <- e[,.(auc=auc(pooled_score,hit)),by=.(TF,tissue)][!is.na(auc)][,.(tfs_tested=.N,mean_auroc=mean(auc)),by=tissue]
  if (nrow(by_site)) gene_rows[[length(gene_rows)+1L]] <- by_site[,.(source=s,scope=tissue,tfs_tested,
    edges=NA_integer_,edges_known_target=NA_integer_,mean_auroc,median_auroc=NA_real_,perm_mean_auroc=NA_real_,perm_p=NA_real_)]
  for (cut in c(0.05)) {
    tab <- table(factor(e$P<cut,levels=c(FALSE,TRUE)),factor(e$hit,levels=c(FALSE,TRUE)))
    ft <- fisher.test(tab)
    diff_rows[[length(diff_rows)+1L]] <- data.table(source=s,threshold=paste0("P<",cut),
      differential_edges=sum(e$P<cut),differential_known=tab["TRUE","TRUE"],
      other_known=tab["FALSE","TRUE"],odds_ratio=unname(ft$estimate),p=ft$p.value)
  }
}
gene_level <- rbindlist(gene_rows)
fwrite(gene_level,file.path(out,"edge_validation_gene_level.csv"))
fwrite(rbindlist(diff_rows),file.path(out,"sex_differential_edges_vs_db.csv"))
print(gene_level[scope=="all tissues"]); print(rbindlist(diff_rows))
tf_auc <- rbindlist(auc_by_tf)
fig_a <- ggplot(tf_auc,aes(source,auc))+
  geom_hline(yintercept=0.5,linetype=2,colour="grey55")+
  geom_violin(fill="#BFDCD5",colour=NA,alpha=.8)+
  geom_point(position=position_jitter(width=.12,height=0,seed=3),size=2.4,colour="#486EA1",alpha=.8)+
  labs(x=NULL,y="Per-TF AUROC (known targets vs other edges)",
       title="Network scores for documented TF targets",
       caption="Each point is one TF; the dashed line is chance.")+tx_theme("minimal")
ggsave(file.path(out,"edge_validation_gene_level.pdf"),fig_a,width=7,height=5.5,device=grDevices::pdf)
ggsave(file.path(out,"edge_validation_gene_level.png"),fig_a,width=7,height=5.5,dpi=TX_DPI,bg="white")

## Part B: ENST TSS-level validation ---------------------------------------------------------------
if (is.na(peaks_file)) {
  message("No PEAKS_BED given: skipping the TSS-level analysis.")
} else {
  pairs <- unique(fread(file.path(net,"network_candidate_pairs.csv"))[,.(tissue,group,gene_symbol,transcript_id,
                                                                        promoter,sibling,sibling_promoter)])
  parse_tss <- function(p) as.integer(sub("^.*:","",p))
  pairs[,`:=`(tss=parse_tss(promoter),sib_tss=parse_tss(sibling_promoter),chrom=sub("^[^:]*:([^:]*):.*$","\\1",promoter))]
  pairs[,separation:=abs(tss-sib_tss)]
  usable <- pairs[separation>2L*W]
  message(nrow(usable)," of ",nrow(pairs)," sibling pairs have TSSs more than ",2L*W," bp apart")
  peaks <- load_tf_peaks(peaks_file,tfs=unique(edges$TF))
  setkey(peaks,chrom,start,end)
  loci <- unique(rbind(usable[,.(promoter,chrom,tss)],usable[,.(promoter=sibling_promoter,chrom,tss=sib_tss)]))
  loci[,`:=`(lo=tss-W,hi=tss+W)]
  setkey(loci,chrom,lo,hi)
  ov <- foverlaps(peaks,loci,by.x=c("chrom","start","end"),by.y=c("chrom","lo","hi"),nomatch=NULL)
  supported <- unique(ov[,.(promoter,TF)])
  supported[,has_peak:=TRUE]
  sc <- edges[,.(TF,promoter,tissue,pooled_score)]
  x <- merge(usable,sc,by=c("promoter","tissue"),allow.cartesian=TRUE)
  setnames(x,"pooled_score","score_anchor")
  x <- merge(x,sc[,.(TF,sibling_promoter=promoter,tissue,score_sibling=pooled_score)],
             by=c("TF","sibling_promoter","tissue"))
  x <- merge(x,supported[,.(promoter,TF,peak_anchor=has_peak)],by=c("promoter","TF"),all.x=TRUE)
  x <- merge(x,supported[,.(sibling_promoter=promoter,TF,peak_sibling=has_peak)],
             by=c("sibling_promoter","TF"),all.x=TRUE)
  x[is.na(peak_anchor),peak_anchor:=FALSE]; x[is.na(peak_sibling),peak_sibling:=FALSE]
  x[,support:=fifelse(peak_anchor & peak_sibling,"both",fifelse(peak_anchor,"anchor only",
                      fifelse(peak_sibling,"sibling only","neither")))]
  x[,score_gap:=score_anchor-score_sibling]
  fwrite(x,file.path(out,"edge_validation_tss_level.csv"))
  disc <- x[support %chin% c("anchor only","sibling only") & score_gap!=0]
  disc[,concordant:=(support=="anchor only" & score_gap>0) | (support=="sibling only" & score_gap<0)]
  one <- function(d) {
    n <- nrow(d); k <- sum(d$concordant)
    if (!n) return(data.table(n=0L,concordant=0L,fraction=NA_real_,lower=NA_real_,upper=NA_real_,p=NA_real_))
    bt <- binom.test(k,n,0.5)
    data.table(n=n,concordant=k,fraction=k/n,lower=bt$conf.int[1L],upper=bt$conf.int[2L],p=bt$p.value)
  }
  summ <- rbindlist(list(disc[,one(.SD)][,group:="All pairs"],disc[,one(.SD),by=group]),use.names=TRUE)
  summ[,windows_bp:=W]
  fwrite(summ,file.path(out,"edge_validation_tss_summary.csv"))
  print(x[,.N,by=support]); print(summ)
  fig_b <- ggplot(summ[!is.na(fraction)],aes(group,fraction))+
    geom_hline(yintercept=0.5,linetype=2,colour="grey55")+
    geom_pointrange(aes(ymin=lower,ymax=upper),colour="#327B87",size=1.1,linewidth=1.1)+
    geom_text(aes(label=paste0("n=",n)),vjust=-1.6,size=TX_LAB*.85)+
    scale_y_continuous(limits=c(0,1),labels=scales::label_percent())+
    labs(x=NULL,y="Pairs where the higher score is at the promoter with the peak",
         title="TSS-resolved agreement with ChIP peaks",
         caption=sprintf("Peaks within +/- %d bp of the ENST TSS at one promoter of a sibling pair only.",W))+tx_theme("minimal")
  ggsave(file.path(out,"edge_validation_tss_level.pdf"),fig_b,width=7,height=5.5,device=grDevices::pdf)
  ggsave(file.path(out,"edge_validation_tss_level.png"),fig_b,width=7,height=5.5,dpi=TX_DPI,bg="white")
}
