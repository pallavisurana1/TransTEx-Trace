# Rscript 29_transtex_both_controls.R RUNS [F2_RESULTS] [OUTPUT]
# Reuse saved M1/M2/F1 calls, run the same gene-set test on F1/F2,
# then track each original TF in the three equally sized contrasts.
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
source(file.path(dirname(script),"tf_db_helpers.R"))
args <- commandArgs(TRUE)
runs <- normalizePath(args[1])
previous <- file.path(runs,"results/7_tf_programs")
f2 <- if (length(args)>1L) args[2] else file.path(runs,"results/6_split_null_female")
out <- if (length(args)>2L) args[3] else previous
dir.create(out,recursive=TRUE,showWarnings=FALSE)
db_dir <- file.path(dirname(runs),"validation_datasets")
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

old <- fread(file.path(runs,"results/6_split_null/null_tsp_calls.csv"))
observed <- fread(file.path(previous,"tf_program_enrichment_observed.csv"))
candidates <- observed[source=="hTFtarget" & significant==TRUE,
                       .(tissue,TF,original_group=group,full_FDR=FDR)]
coverage <- fread(file.path(previous,"all_tissue_test_coverage.csv"))
stopifnot(uniqueN(coverage$tissue)==18)
detail <- list()
all_tests <- list()
for (r in 1:5) {
  # In the earlier M1 vs F1 table, side B plus shared reconstructs F1.
  one <- old[replicate==r & contrast=="sex" & side %in% c("B_only","shared"),
             .(transcript_id,gene_id,tissue,F1=TRUE)]
  two <- fread(file.path(f2,sprintf("N_r%02d_F2_TSp.csv",r)),
               select=c("transcript_id","gene_id","tissue_set"))
  setnames(two,"tissue_set","tissue")
  two[, F2:=TRUE]
  ff <- merge(one,two,by=c("transcript_id","gene_id","tissue"),all=TRUE)
  ff[,side:=fifelse(is.na(F1),"B_only",fifelse(is.na(F2),"A_only","shared"))]
  calls <- rbind(old[replicate==r,.(contrast,transcript_id,gene_id,tissue,side)],
                 ff[,.(contrast="female_same",transcript_id,gene_id,tissue,side)])
  for (cn in c("sex","same_sex","female_same")) {
    cc <- calls[contrast==cn,.(transcript_id,gene=sub("\\..*$","",gene_id),tissue,group=side)]
    res <- run_enrichment(cc,c("A_only","B_only"))
    all_tests[[length(all_tests)+1L]] <- res[,.(replicate=r,contrast=cn,tissue,group,source,TF,
                                               hits,fold,p,FDR,significant)]
    for (arm in c("A_only","B_only")) {
      x <- merge(candidates,res[source=="hTFtarget" & group==arm,
                .(tissue,TF,fold,FDR,significant)],by=c("tissue","TF"),all.x=TRUE)
      # Track M1 and F1 wherever present. The opposite-sex control uses
      # the second arm. Retain both orientations for sensitivity checks.
      female <- x$original_group=="Female only"
      desired <- if (cn=="female_same") ifelse(female,"A_only","B_only") else
                                          ifelse(female,"B_only","A_only")
      x[, `:=`(replicate=r,contrast=cn,arm=arm,matched=arm==desired)]
      detail[[length(detail)+1L]] <- x
    }
  }
}
detail <- rbindlist(detail)
tests <- rbindlist(all_tests)
fwrite(tests,file.path(out,"split_TF_tests_both_controls.csv.gz"))
fwrite(detail,file.path(out,"tf_recurrence_both_controls.csv"))
counts <- detail[matched==TRUE,.(recovered=sum(significant %in% TRUE),tested=sum(!is.na(FDR))),
                 by=.(tissue,original_group,replicate,contrast)]
paired <- dcast(counts,tissue+original_group+replicate~contrast,value.var="recovered")
paired[,above_both:=sex>pmax(same_sex,female_same)]
fwrite(paired,file.path(out,"tf_recurrence_paired_both_controls.csv"))
# Verify the historical M/F and M/M counts exactly.
old_counts <- fread(file.path(previous,"all_tissue_paired_counts.csv"))
check <- merge(old_counts,paired,by=c("replicate","tissue","original_group"))
stopifnot(nrow(check)==nrow(paired),all(check$sex.x==check$sex.y),
          all(check$same_sex.x==check$same_sex.y))
# Each bubble is a count; dashes mark tested zeros, crosses untestable sets.
# A common area scale and adjacent M/F columns allow direct comparisons.
shape_layers <- function(d,x,y,title) {
  ggplot(d,aes(.data[[x]],.data[[y]]))+
    geom_point(data=d[!is.na(n) & n>0],aes(size=n),colour="#306979",alpha=.92)+
    geom_point(data=d[!is.na(n) & n==0],shape=95,colour="grey48",size=2)+
    geom_point(data=d[is.na(n)],shape=4,colour="grey55",size=1.5)+
    scale_size_area(name="TF programs",max_size=8,limits=c(0,45),breaks=c(1,5,15,45))+
    labs(x=NULL,y=NULL,title=title)+theme_classic(base_size=10)+
    theme(panel.grid=element_blank(),axis.line=element_blank(),axis.ticks=element_blank(),
          axis.text=element_text(size=9,colour="black"),plot.title=element_text(size=11,face="bold"),
          strip.background=element_blank(),strip.text=element_text(size=9),
          legend.position="bottom")
}
coverage[,sex_label:=sub(" only","",group)]
coverage[,tissue:=factor(tissue,levels=rev(sort(unique(tissue))))]
counts[,label:=paste0(tissue," (",substr(original_group,1,1),")")]
counts[,contrast:=factor(contrast,c("sex","same_sex","female_same"),
                          c("Male–female","Male–male","Female–female"))]
counts[,n:=fifelse(tested==0,NA_integer_,recovered)]
left <- shape_layers(coverage,"sex_label","tissue","Full-sample enrichment")
right <- shape_layers(counts,"replicate","label","Recurrence by donor split")+
  facet_grid(.~contrast)+scale_x_continuous(breaks=1:5)+labs(x="Split")
plate <- cowplot::plot_grid(left + theme(legend.position="none"), right, nrow=1, rel_widths=c(.8,1.8))
for (ext in c("pdf","png")) ggsave(file.path(out,paste0("figure2_tf_programs.",ext)),plate,
                                   width=8.2,height=4.4,dpi=1200,bg="white")
print(paired[,.(splits_above_both=sum(above_both)),by=.(tissue,original_group)])
