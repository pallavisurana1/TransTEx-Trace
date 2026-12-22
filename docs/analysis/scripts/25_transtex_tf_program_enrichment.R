# Usage: Rscript 25_transtex_tf_program_enrichment.R RUNS OUTPUT DB_DIR [NULL_DIR]
#
# Do the genes behind sex-unique TSp calls share TF programs?
# For each of the 18 shared tissues, genes with a male-only (or female-only) TSp transcript are tested
# for over-representation of each TF's target set (TRRUST, KnockTF, hTFtarget) against a background of
# all genes with a TSp call in that tissue in either sex. BH correction is applied within each database.
#
# Calibration (optional): NULL_DIR = results/6_split_null from 24_transtex_split_null.R. The identical
# test is run on the same-sex split (male vs male) and on the equal-n sex split (male vs female). A
# sex-specific program claim needs clearly more significant programs in the sex split than in the
# same-sex split; the observed full-sample numbers alone cannot show that.
#
# DB_DIR files and formats are described in tf_db_helpers.R. Outputs go to OUTPUT:
#   tf_program_enrichment_observed.csv, programs_significant.csv,
#   program_calibration.csv (when NULL_DIR is given), tf_program_top.pdf/.png
suppressPackageStartupMessages(library(data.table))
script_dir <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(script_dir,"figure_theme.R"))
source(file.path(script_dir,"tf_db_helpers.R"))
args <- commandArgs(TRUE)
runs <- args[1]; out <- args[2]; db_dir <- args[3]
null_dir <- if (length(args)>=4L) args[4L] else NA_character_
dir.create(out,recursive=TRUE,showWarnings=FALSE)
MIN_SET_IN_BG <- 5L    # smallest TF target set (within the background) that is tested
MIN_FG <- 10L          # smallest foreground gene list that is tested
MIN_HITS <- 3L         # overlap needed to call a program significant
FDR_CUT <- 0.05

db <- load_tf_databases(db_dir)
sets <- split(db$target,paste(db$source,db$TF,sep="|"))
sets <- lapply(sets,unique)
set_info <- data.table(set=names(sets),source=sub("\\|.*$","",names(sets)),TF=sub("^[^|]*\\|","",names(sets)))

# Stable Ensembl gene id -> upper-case symbol.
ann <- as.data.table(readRDS(file.path(runs,"TransTEx_GTEx_v11_transcripts_flat.rds")))
sym <- unique(ann[,.(gene=sub("\\..*$","",as.character(gene_id)),symbol=toupper(as.character(gene_symbol)))])
sym <- sym[nzchar(symbol) & !is.na(symbol)]
sym <- sym[!duplicated(gene)]
rm(ann)

ora <- function(fg,bg) {
  bg <- unique(bg); fg <- intersect(unique(fg),bg)
  nbg <- length(bg); nfg <- length(fg)
  if (nfg<MIN_FG) return(NULL)
  rows <- lapply(seq_along(sets),function(i) {
    in_bg <- sets[[i]][sets[[i]] %chin% bg]
    kb <- length(in_bg)
    if (kb<MIN_SET_IN_BG) return(NULL)
    h <- sum(fg %chin% in_bg)
    data.table(set=names(sets)[i],hits=h,set_in_background=kb,n_foreground=nfg,n_background=nbg,
               expected=nfg*kb/nbg,p=phyper(h-1L,kb,nbg-kb,nfg,lower.tail=FALSE))
  })
  r <- rbindlist(rows)
  if (nrow(r)) r[,fold:=hits/expected]
  r
}

# calls: transcript_id, gene (stable id), tissue, group. Background = genes with any call in the tissue.
run_enrichment <- function(calls,groups) {
  calls <- merge(calls,sym,by="gene")
  res <- list()
  for (site in unique(calls$tissue)) {
    bg <- unique(calls[tissue==site,symbol])
    for (g in groups) {
      r <- ora(unique(calls[tissue==site & group==g,symbol]),bg)
      if (!is.null(r) && nrow(r)) res[[length(res)+1L]] <- cbind(tissue=site,group=g,r)
    }
  }
  if (!length(res)) return(data.table())
  res <- merge(rbindlist(res),set_info,by="set")
  res[,FDR:=p.adjust(p,"BH"),by=source]
  res[,significant:=FDR<=FDR_CUT & hits>=MIN_HITS & fold>1]
  res[]
}

## Observed full-sample runs ---------------------------------------------------------------------
five <- file.path(runs,"results/1_classification/five_class")
eligibility <- fread(file.path(runs,"results/1_classification/rin7_sex_runs","1_tissue_eligibility.csv"))
shared_tissues <- eligibility[shared_included==TRUE,SMTS]
read_tsp <- function(prefix) {
  d <- fread(file.path(five,paste0(prefix,"_five_class.csv")),
             select=c("transcript_id","gene_id","classification","tissue_set"))
  d[classification=="TSp" & tissue_set %chin% shared_tissues,
    .(transcript_id,gene=sub("\\..*$","",gene_id),tissue=tissue_set)]
}
m <- read_tsp("2_male"); f <- read_tsp("2_female")
m[,male:=TRUE]; f[,female:=TRUE]
obs <- merge(m,f,by=c("transcript_id","gene","tissue"),all=TRUE)
obs[,group:=fifelse(!is.na(male) & !is.na(female),"Shared",fifelse(!is.na(male),"Male only","Female only"))]
observed <- run_enrichment(obs[,.(transcript_id,gene,tissue,group)],c("Male only","Female only"))
if (!nrow(observed)) stop("No tissue/group had enough genes and TF sets to test; check DB_DIR gene symbols.")
fwrite(observed,file.path(out,"tf_program_enrichment_observed.csv"))
sig <- observed[significant==TRUE][order(FDR,p)]
fwrite(sig,file.path(out,"programs_significant.csv"))
obs_summary <- observed[,.(tests=.N,significant=sum(significant)),by=.(source,group)]
print(obs_summary)

## Null calibration -------------------------------------------------------------------------------
if (!is.na(null_dir)) {
  nul <- fread(file.path(null_dir,"null_tsp_calls.csv"))
  nul[,gene:=sub("\\..*$","",gene_id)]
  cal <- list()
  focus <- list()
  # Follow the same TF identities as in the full sample, retaining the
  # original BH family across tissues, groups and TFs within each database.
  candidates <- sig[source=="hTFtarget", .(tissue, TF, original_group=group, full_sample_FDR=FDR)]
  for (r in sort(unique(nul$replicate))) for (cn in unique(nul$contrast)) {
    x <- nul[replicate==r & contrast==cn]
    labels <- if (cn=="sex") c(A_only="Male only",B_only="Female only",shared="Shared")
              else c(A_only="Male A only",B_only="Male B only",shared="Shared")
    x[,group:=labels[side]]
    res <- run_enrichment(x[,.(transcript_id,gene,tissue,group)],setdiff(unname(labels),"Shared"))
    if (nrow(candidates)) {
      design <- copy(candidates)
      design[, group := if (cn=="sex") original_group else
        fifelse(original_group=="Male only","Male A only","Male B only")]
      scores <- res[source=="hTFtarget", .(tissue,TF,group,hits,fold,FDR,significant)]
      focus[[length(focus)+1L]] <- merge(design,scores,by=c("tissue","TF","group"),all.x=TRUE)[,
        `:=`(replicate=r,contrast=cn)]
    }
    if (nrow(res)) cal[[length(cal)+1L]] <- res[,.(tests=.N,significant=sum(significant),
        nominal_p001=sum(p<0.001 & hits>=MIN_HITS & fold>1)),by=source][,`:=`(replicate=r,contrast=cn)]
  }
  detail <- rbindlist(focus)
  stopifnot(uniqueN(detail$replicate)==5L, uniqueN(detail$contrast)==2L)
  fwrite(detail,file.path(out,"all_tissue_TF_recurrence.csv"))
  counts <- detail[,.(rediscovered=sum(significant %in% TRUE),tested=sum(!is.na(FDR))),
                   by=.(replicate,contrast,tissue,original_group)]
  paired <- dcast(counts,replicate+tissue+original_group~contrast,value.var="rediscovered")
  paired[,excess:=sex-same_sex]
  fwrite(paired,file.path(out,"all_tissue_paired_counts.csv"))
  # A missing test is different from zero discoveries. Open symbols on the
  # left of the observed panels mark groups without any eligible test.
  grid <- CJ(tissue=shared_tissues,group=c("Male only","Female only"))
  obs_counts <- observed[source=="hTFtarget",.(tested=.N,n=sum(significant)),by=.(tissue,group)]
  grid <- merge(grid,obs_counts,all.x=TRUE)
  fwrite(grid,file.path(out,"all_tissue_test_coverage.csv"))
  grid[,value:=fifelse(is.na(tested),-3L,n)]
  style <- theme_classic(base_size=10)+theme(panel.grid=element_blank(),legend.position="none",
    plot.title=element_text(size=11,face="bold"),axis.text=element_text(size=9,colour="black"))
  make_panel <- function(sex_label,colour) {
    d <- grid[group==sex_label]
    ggplot(d,aes(value,factor(tissue,levels=rev(sort(shared_tissues)))))+
      geom_point(shape=ifelse(is.na(d$tested),1,16),colour=colour,size=2)+
      scale_x_continuous(breaks=c(-3,0,10,20,30,40),labels=c("—","0","10","20","30","40"))+
      labs(title=paste(sub(" only","",sex_label),"TSp programs"),x="Significant TF programs",y=NULL)+style
  }
  panel_excess <- function(label,colour) {
    d <- paired[original_group==label]
    ggplot(d,aes(excess,factor(tissue,levels=rev(sort(unique(tissue))))))+
      geom_point(aes(group=factor(replicate)),position=position_jitter(width=0,height=.22,seed=475),
                 colour=colour,size=1.7)+
      labs(title=paste(sub(" only","",label),"recurrence"),x="Rediscoveries above control",y=NULL)+style
  }
  plate <- patchwork::wrap_plots(make_panel("Male only","#477999"),make_panel("Female only","#985476"),
    panel_excess("Male only","#477999"),panel_excess("Female only","#985476"),ncol=2,heights=c(2,1))
  for (ext in c("pdf","png")) ggsave(file.path(out,paste0("figure2_tf_programs.",ext)),plate,
    width=8,height=6.5,dpi=1200,bg="white")
  # Retain the earlier two-tissue exports for existing analyses.
  focus_detail <- detail[(tissue=="Spleen" & original_group=="Male only") |
                         (tissue=="Adrenal Gland" & original_group=="Female only")]
  fwrite(focus_detail,file.path(out,"spleen_adrenal_TF_recurrence.csv"))
  counts <- focus_detail[,.(rediscovered=sum(significant %in% TRUE),tested=sum(!is.na(FDR)),
                      original=.N),by=.(replicate,contrast,tissue)]
  fwrite(counts,file.path(out,"spleen_adrenal_paired_counts.csv"))
  # Match the side of the contrast: spleen M1 versus M1, adrenal F1 versus M2.
  # Missing tests stay identifiable in the tested column.
  counts[,contrast:=factor(contrast,c("same_sex","sex"),c("Male vs male","Male vs female"))]
  panel <- ggplot(counts,aes(contrast,rediscovered,group=factor(replicate),colour=factor(replicate)))+
    geom_line(linewidth=.7,alpha=.7)+geom_point(size=2.6)+
    facet_wrap(~tissue,scales="free_y")+
    labs(title="Recurrence of full-sample TF enrichments",x=NULL,y="TFs passing BH FDR ≤ 5%",colour="Split")+
    tx_theme("minimal")
  ggsave(file.path(out,"spleen_adrenal_paired_comparison.pdf"),panel,width=7,height=3.5)
  ggsave(file.path(out,"spleen_adrenal_paired_comparison.png"),panel,width=7,height=3.5,dpi=600,bg="white")
  cal <- rbindlist(cal)
  fwrite(cal,file.path(out,"program_calibration.csv"))
  cal_summary <- cal[,.(mean_significant=mean(significant),min_significant=min(significant),
                        max_significant=max(significant),mean_nominal_p001=mean(nominal_p001),
                        replicates=.N),by=.(source,contrast)]
  fwrite(cal_summary,file.path(out,"program_calibration_summary.csv"))
  print(cal_summary)
  fig_cal <- ggplot(cal,aes(contrast,significant,colour=contrast))+
    geom_point(position=position_jitter(width=.08,height=0,seed=1),size=3.6)+
    facet_wrap(~source,scales="free_y")+
    scale_colour_manual(values=c(same_sex="#8291A4",sex="#327B87"),guide="none")+
    scale_x_discrete(labels=c(same_sex="Male vs male",sex="Male vs female"))+
    labs(x=NULL,y="Significant TF programs (BH FDR <= 5%)",
         title="Programs in sex splits versus same-sex splits (equal n)")+tx_theme("minimal")
  ggsave(file.path(out,"program_calibration.pdf"),fig_cal,width=9,height=4.5,device=grDevices::pdf)
  ggsave(file.path(out,"program_calibration.png"),fig_cal,width=9,height=4.5,dpi=TX_DPI,bg="white")
}

## Figure: strongest observed programs --------------------------------------------------------------
if (nrow(sig)) {
  top <- head(sig,30L)
  top[,label:=paste(TF,source,sep=" | ")]
  top[,panel:=paste(tissue,group,sep=" | ")]
  fig <- ggplot(top,aes(fold,reorder(paste(label,panel,sep="  "),-FDR),size=hits,colour=group))+
    geom_vline(xintercept=1,linetype=2,colour="grey60")+geom_point()+
    scale_colour_manual(values=c("Male only"="#486EA1","Female only"="#996180"))+
    labs(x="Observed / expected target genes",y=NULL,colour=NULL,size="Target genes",
         title="Strongest TF programs in sex-unique TSp calls")+tx_theme("minimal")
  ggsave(file.path(out,"tf_program_top.pdf"),fig,width=11,height=8,device=grDevices::pdf)
  ggsave(file.path(out,"tf_program_top.png"),fig,width=11,height=8,dpi=TX_DPI,bg="white")
} else message("No program passed FDR <= ",FDR_CUT," in the observed analysis.")
