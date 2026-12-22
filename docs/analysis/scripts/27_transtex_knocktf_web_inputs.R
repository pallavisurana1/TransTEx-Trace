# Usage: Rscript 27_transtex_knocktf_web_inputs.R RUNS export [NULL_DIR]
#        Rscript 27_transtex_knocktf_web_inputs.R RUNS collect
#
# Use the KnockTF 2.0 web tools (https://bio.liclab.net/KnockTFv2/ , menu Analysis) instead of
# downloading the whole database.
#
# export : writes ready-to-paste files to inputs/knocktf_web/
#   ORA_<tissue>__<group>.txt     gene symbols with a male-only / female-only TSp call -> "T(co)F Enrichment"
#   ORA_background_<tissue>.txt   all genes with a TSp call in the tissue (use as background if offered)
#   GSEA_<tissue>.rnk             gene <tab> score, ranked: signed -log10 P of the female-vs-male usage
#                                  test (positive = higher usage in females) -> "T(co)F Enrichment (GSEA)"
#   NULLCHECK_*.txt               (with NULL_DIR) the same kind of lists from the male-vs-male and
#                                  male-vs-female equal-n splits for the 4 tissues with most calls; submit a
#                                  few so you can see how many T(co)Fs come up by chance
#   tf_list_for_search.txt        TFs in the network, for the Search page (restrict to human)
# Submit each file, save the results table as inputs/knocktf_web/results/<same name>.csv (or .tsv/.txt).
#
# collect: reads those results tables, detects the TF, P and FDR columns by pattern, and writes
#   results/7_tf_programs/knocktf_web_enrichment_all.csv and knocktf_web_summary.csv.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(TRUE)
runs <- args[1]; mode <- args[2]
null_dir <- if (length(args)>=3L) args[3L] else NA_character_
stopifnot(mode %in% c("export","collect"))
web <- file.path(runs,"inputs/knocktf_web")
dir.create(file.path(web,"results"),recursive=TRUE,showWarnings=FALSE)
safe <- function(x) gsub("[^A-Za-z0-9]+","_",x)

if (mode=="export") {
  ann <- as.data.table(readRDS(file.path(runs,"TransTEx_GTEx_v11_transcripts_flat.rds")))
  sym <- unique(ann[,.(gene=sub("\\..*$","",as.character(gene_id)),symbol=toupper(as.character(gene_symbol)))])
  sym <- sym[nzchar(symbol) & !is.na(symbol)][!duplicated(gene)]
  rm(ann)
  eligibility <- fread(file.path(runs,"results/1_classification/rin7_sex_runs","1_tissue_eligibility.csv"))
  shared_tissues <- eligibility[shared_included==TRUE,SMTS]
  five <- file.path(runs,"results/1_classification/five_class")
  read_tsp <- function(prefix) fread(file.path(five,paste0(prefix,"_five_class.csv")),
      select=c("transcript_id","gene_id","classification","tissue_set"))[
      classification=="TSp" & tissue_set %chin% shared_tissues,
      .(transcript_id,gene=sub("\\..*$","",gene_id),tissue=tissue_set)]
  m <- read_tsp("2_male")[,male:=TRUE]; f <- read_tsp("2_female")[,female:=TRUE]
  obs <- merge(m,f,by=c("transcript_id","gene","tissue"),all=TRUE)
  obs[,group:=fifelse(!is.na(male) & !is.na(female),"Shared",fifelse(!is.na(male),"Male only","Female only"))]
  obs <- merge(obs,sym,by="gene")
  n_written <- 0L
  for (site in shared_tissues) {
    bg <- unique(obs[tissue==site,symbol])
    writeLines(bg,file.path(web,sprintf("ORA_background_%s.txt",safe(site))))
    for (g in c("Male only","Female only")) {
      genes <- unique(obs[tissue==site & group==g,symbol])
      if (length(genes)>=10L) {
        writeLines(genes,file.path(web,sprintf("ORA_%s__%s.txt",safe(site),safe(g)))); n_written <- n_written+1L
      }
    }
  }
  # Ranked lists from the sex-only edgeR usage screen (transcript level -> best transcript per gene).
  us <- fread(file.path(runs,"results/4_usage_edger/sex_only_all_tsp/tsp_usage_tests.csv"))
  us[,gene:=sub("\\..*$","",gene_id)]
  us <- merge(us,sym,by="gene")
  us[,score:=sign(logFC)*-log10(P.Value)]   # edgeR coef "sexFemale" (Male = reference): positive = higher in females
  for (site in unique(us$tissue)) {
    x <- us[tissue==site][order(-abs(score))][!duplicated(symbol)][order(-score)]
    if (nrow(x)>=50L) fwrite(x[,.(symbol,score)],file.path(web,sprintf("GSEA_%s.rnk",safe(site))),
                             sep="\t",col.names=FALSE)
  }
  edges <- fread(file.path(runs,"results/3_fig2_network_tf/all_tsp/netzoopy/lioness_differential_edges.csv"),select="TF")
  writeLines(sort(unique(toupper(edges$TF))),file.path(web,"tf_list_for_search.txt"))
  if (!is.na(null_dir)) {
    nul <- fread(file.path(null_dir,"null_tsp_calls.csv"))
    nul[,gene:=sub("\\..*$","",gene_id)]
    nul <- merge(nul,sym,by="gene")
    top_tissues <- nul[replicate==1L & contrast=="sex",.N,by=tissue][order(-N)][1:min(4L,.N),tissue]
    for (cn in unique(nul$contrast)) for (sd in c("A_only","B_only")) for (site in top_tissues) {
      genes <- unique(nul[replicate==1L & contrast==cn & side==sd & tissue==site,symbol])
      if (length(genes)>=10L) writeLines(genes,file.path(web,sprintf("NULLCHECK_%s_%s_%s.txt",cn,sd,safe(site))))
    }
  }
  writeLines(c("Files for the KnockTF 2.0 web tools (Analysis menu).",
    "ORA_*.txt  -> T(co)F Enrichment (gene list). Use ORA_background_<tissue>.txt as background if the page allows.",
    "GSEA_*.rnk -> T(co)F Enrichment (GSEA). Positive scores = higher usage in females.",
    "NULLCHECK_*.txt -> submit a few as controls; sex-split lists should return more T(co)Fs than same-sex ones.",
    "Save each results table into inputs/knocktf_web/results/ under the same base name, then run the collect step."),
    file.path(web,"README.txt"))
  message("Wrote ",n_written," ORA lists, ranked lists and the TF search list to ",web)
}

if (mode=="collect") {
  files <- list.files(file.path(web,"results"),pattern="\\.(csv|tsv|txt)$",full.names=TRUE)
  if (!length(files)) stop("No results found in ",file.path(web,"results"),call.=FALSE)
  pick <- function(d,patterns) { for (p in patterns) { h <- grep(p,names(d),ignore.case=TRUE,value=TRUE); if (length(h)) return(h[1L]) }; NA_character_ }
  all <- rbindlist(lapply(files,function(fn) {
    d <- fread(fn,quote="",fill=TRUE)
    tf <- pick(d,c("^T\\(?co\\)?F","^TF$","factor","name","^tf"))
    p  <- pick(d,c("^p[._ -]?val","^pvalue","^p$"))
    q  <- pick(d,c("fdr","adj","q[._ -]?val"))
    if (is.na(tf) || is.na(p)) { message("Skipping ",basename(fn),": cannot find TF/P columns. Columns: ",paste(names(d),collapse=", ")); return(NULL) }
    message(basename(fn),": TF=",tf," P=",p," FDR=",ifelse(is.na(q),"none",q))
    data.table(file=sub("\\.[^.]+$","",basename(fn)),TF=toupper(as.character(d[[tf]])),
               p=as.numeric(d[[p]]),FDR=if (is.na(q)) NA_real_ else as.numeric(d[[q]]))
  }),fill=TRUE)
  all[is.na(FDR),FDR:=p.adjust(p,"BH"),by=file]
  dir.create(file.path(runs,"results/7_tf_programs"),recursive=TRUE,showWarnings=FALSE)
  fwrite(all,file.path(runs,"results/7_tf_programs","knocktf_web_enrichment_all.csv"))
  summ <- all[,.(tfs_tested=.N,significant_fdr05=sum(FDR<=0.05,na.rm=TRUE),top_tf=TF[which.min(p)]),by=file][order(file)]
  fwrite(summ,file.path(runs,"results/7_tf_programs","knocktf_web_summary.csv"))
  print(summ)
}
