# Rscript 12_transtex_table1.R [runs directory] [output directory]
library(data.table)
a <- commandArgs(TRUE)
script <- normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)))
runs <- if(length(a)) a[1] else dirname(dirname(script))
out <- if(length(a)>1) a[2] else file.path(runs,"results/1_classification/table1")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
classes <- c("Low","Null","Wide","TSp","TEn")
b_order <- c("Low","Null","TEn","TSp","Wide")
labels <- c(mo="Male only (m.o.)",fo="Female only (f.o.)",po="Pooled overall (po)",ps="Pooled shared")
files <- c(mo="2_male",fo="2_female",po="1_pooled",ps="4_pooled_shared")
runs_data <- lapply(files,function(file) fread(file.path(runs,"results/1_classification/five_class",
    paste0(file,"_five_class.csv")),select=c("transcript_id","gene_id","classification","tissue_set")))
stopifnot(all(vapply(runs_data,function(d) nrow(d)==385659L && !anyDuplicated(d$transcript_id) &&
    identical(d$transcript_id,runs_data$po$transcript_id) && identical(d$gene_id,runs_data$po$gene_id) &&
    all(d$classification %in% classes),logical(1))))
fmt <- function(n) format(n,big.mark=",",trim=TRUE,scientific=FALSE)
combined <- rbindlist(lapply(names(runs_data)[1:3],function(name)
    runs_data[[name]][,.(transcripts=.N,genes=uniqueN(gene_id)),by=classification][,run:=name]))
stopifnot(all(combined[,sum(transcripts),by=run]$V1==385659L))
combined[,display:=paste0(fmt(transcripts)," (",fmt(genes),")")]
ta <- dcast(combined,run~classification,value.var="display")
ta <- ta[match(names(labels)[1:3],run),c("run",classes),with=FALSE]
ta[,run:=labels[run]]
fwrite(ta,file.path(out,"1a_transcripts_and_genes.csv"))
fwrite(combined[,!"display"],file.path(out,"1a_counts_numeric.csv"))

# For the diagonal, a transcript has a same-class sibling only if its gene
# has at least two transcripts in that class. For off-diagonal cells,
# every destination transcript of an anchor gene is a sibling.
sibling_table <- function(d,group,levels) {
    n <- d[,.(transcripts=.N),by=c("gene_id",group)]
    setnames(n,group,"category")
    sizes <- n[,.(anchor_genes=.N,anchor_transcripts=sum(transcripts)),by=category]
    x <- merge(n[,.(gene_id,source=category,source_n=transcripts)],
               n[,.(gene_id,destination=category,destination_n=transcripts)],
               by="gene_id",allow.cartesian=TRUE)
    x <- x[source!=destination | source_n>=2L]
    detail <- x[,.(sibling_transcripts=sum(destination_n),sibling_genes=.N),by=.(source,destination)]
    cells <- merge(CJ(source=levels,destination=levels),detail,all.x=TRUE)
    cells[is.na(sibling_transcripts),`:=`(sibling_transcripts=0L,sibling_genes=0L)]
    cells <- merge(cells,sizes,by.x="source",by.y="category",all.x=TRUE)
    cells[,sibling_total:=sum(sibling_transcripts),by=source]
    cells[,fraction:=ifelse(sibling_total>0,sibling_transcripts/sibling_total,NA_real_)]
    stopifnot(all(abs(cells[sibling_total>0,sum(fraction),by=source]$V1-1)<1e-14))
    cells[,display:=ifelse(is.na(fraction),"0",sprintf("%s (%.1f%%)",fmt(sibling_transcripts),100*fraction))]
    wide <- dcast(cells,source+anchor_genes+anchor_transcripts+sibling_total~destination,value.var="display")
    wide <- wide[match(levels,source)]
    wide <- wide[,c("source","anchor_genes","anchor_transcripts","sibling_total",levels),with=FALSE]
    list(wide=wide,detail=cells)
}
tb <- lapply(names(runs_data)[1:3],function(k) sibling_table(runs_data[[k]],"classification",b_order))
names(tb) <- names(runs_data)[1:3]
tsp <- lapply(runs_data,function(d) d[classification=="TSp",.(gene_id,transcript_id,tissue=tissue_set)])
stopifnot(all(vapply(tsp,function(d) all(nzchar(d$tissue)&!grepl(";",d$tissue)),logical(1))))
tc <- lapply(tsp,function(d) sibling_table(d,"tissue",sort(unique(d$tissue))))
for(k in names(tb)) fwrite(tb[[k]]$wide,file.path(out,paste0("1b_",k,"_sibling_classes.csv")))
fwrite(rbindlist(lapply(names(tb),function(k) copy(tb[[k]]$detail)[,run:=k])),
       file.path(out,"1b_sibling_classes_numeric.csv"))
for(k in names(tc)) fwrite(tc[[k]]$wide,file.path(out,paste0("1c_",k,"_TSp_sibling_tissues.csv")))
fwrite(rbindlist(lapply(names(tc),function(k) copy(tc[[k]]$detail)[,run:=k])),
       file.path(out,"1c_TSp_sibling_tissues_numeric.csv"))
# Compare tissue assignments for genes and transcripts in the common panel.
cut <- fread(file.path(runs,"results/1_classification/rin7_sex_runs","1_tissue_eligibility.csv"))
shared <- cut[shared_included==TRUE,SMTS]
stopifnot(length(shared)==18L,all(tsp$mo$tissue %in% shared),all(tsp$fo$tissue %in% shared))
sex <- merge(tsp$fo,tsp$mo,by=c("gene_id","transcript_id"),suffixes=c("_female","_male"))
genes_f <- unique(tsp$fo[,.(gene_id,tissue)])
genes_m <- unique(tsp$mo[,.(gene_id,tissue)])
both <- merge(genes_f,genes_m,by=c("gene_id","tissue"))
gene_shared <- uniqueN(intersect(genes_f$gene_id,genes_m$gene_id))
same <- sex[tissue_female==tissue_male]
same_tissue_genes <- unique(same[,.(gene_id,tissue=tissue_female)])
same_tissue_genes[,same_tx:=TRUE]
both[same_tissue_genes,on=.(gene_id,tissue),same_tx:=i.same_tx]
both[is.na(same_tx),same_tx:=FALSE]
summary <- data.table(tissue=sort(shared))
for (entry in list(c("Female genes","fo"),c("Male genes","mo"),c("Pooled shared genes","ps"))) {
    cts <- tsp[[entry[2]]][,.(n=uniqueN(gene_id)),by=tissue]
    summary[cts,on="tissue",(entry[1]):=i.n]
}
summary[both[,.(shared_genes=.N,disjoint_isoform_genes=sum(!same_tx)),by=tissue],on="tissue",
        `:=`(shared_genes=i.shared_genes,disjoint_isoform_genes=i.disjoint_isoform_genes)]
summary[same[,.(same_isoform_shared=.N),by=.(tissue=tissue_female)],on="tissue",
        same_isoform_shared:=i.same_isoform_shared]
for (col in setdiff(names(summary),"tissue")) set(summary,i=which(is.na(summary[[col]])),j=col,value=0L)
summary[,disjoint_fraction:=ifelse(shared_genes>0,disjoint_isoform_genes/shared_genes,NA_real_)]
stopifnot(sum(summary$disjoint_isoform_genes)==32L, nrow(same)==5310L)
fwrite(summary,file.path(out,"1c_shared_tissue_sex_comparison.csv"))
fwrite(both,file.path(out,"1c_shared_tissue_gene_evidence.csv"))
fwrite(sex,file.path(out,"1c_shared_TSp_transcript_assignments.csv"))

esc <- function(x) gsub("[>]","&gt;",gsub("[<]","&lt;",gsub("&","&amp;",as.character(x),fixed=TRUE)))
html_table <- function(d,diag=FALSE) {
    headers <- paste0("<th>",esc(names(d)),"</th>",collapse="")
    body <- vapply(seq_len(nrow(d)),function(i) {
        row <- vapply(d,function(x) as.character(x[i]),character(1))
        active <- if(diag) names(d)==row[1] else rep(FALSE,length(row))
        paste0("<tr>",paste0(ifelse(active,"<td class='anchor'>","<td>"),esc(row),"</td>",collapse=""),"</tr>")
    },character(1))
    paste0("<table><thead><tr>",headers,"</tr></thead><tbody>",paste(body,collapse=""),"</tbody></table>")
}
display_sibling <- function(d) {
    setnames(copy(d),1:4,c("Anchor", "Genes","Anchor transcripts","Sibling transcripts"))
}
disp <- copy(summary)
disp[,disjoint_fraction:=ifelse(is.na(disjoint_fraction),"",sprintf("%.1f%%",100*disjoint_fraction))]
setnames(disp,c("shared_genes","disjoint_isoform_genes","same_isoform_shared","disjoint_fraction"),
              c("Genes in both sexes","Genes with disjoint TSp sets","Identical TSp transcripts","Disjoint share"))
shared_order <- copy(tc$ps$detail)[source!=destination & sibling_transcripts>0]
shared_order <- unique(shared_order[source<destination,.(source,destination,sibling_genes)])
setorder(shared_order,-sibling_genes,source,destination)
fwrite(shared_order,file.path(out,"1c_pooled_shared_cross_tissue_gene_pairs.csv"))
render <- c("<!doctype html><html lang='en'><meta charset='utf-8'><title>TransTEx Table 1</title>",
"<style>body{font:15px system-ui;margin:36px;color:#172e3b} section{margin:26px 0;overflow:auto} table{border-collapse:collapse;font-size:13px} td,th{padding:7px 10px;border-bottom:1px solid #dbe3e8;white-space:nowrap;text-align:right} td:first-child,th:first-child{text-align:left} th{background:#e9f1f5} .anchor{background:#d6e7ef;font-weight:700} p{max-width:930px;line-height:1.55}</style>",
"<h1>Table 1. Transcript classes and sibling isoform distributions</h1>",
"<h2>1A. Transcripts (genes) by TransTEx class</h2>",
"<p>Genes can appear in more than one class. The pooled overall run uses 27 tissues. Female and male runs use the same 18 tissues.</p>",
html_table(ta),"<h2>1B. Alternative transcripts across expression classes</h2>",
"<p>Each row starts from genes with at least one transcript in the anchor class. The highlighted same-class cell requires at least two transcripts from the same gene in that class. Percentages use the sibling transcript total in that row. Genes and transcripts can contribute to multiple rows.</p>",
unlist(lapply(names(tb),function(k) c(paste0("<section><h3>",labels[k],"</h3>"),
    html_table(display_sibling(tb[[k]]$wide),TRUE),"</section>"))),
"<h2>1C. Alternative TSp transcripts across tissue groups</h2>",
"<p>For each anchor tissue, cells count distinct TSp siblings of its TSp genes. The diagonal requires two or more TSp isoforms in the same tissue. Percentages use the row's total TSp siblings.</p>",
unlist(lapply(c("mo","fo","po","ps"),function(k) c(paste0("<section><h3>",labels[k],"</h3>"),
    html_table(display_sibling(tc[[k]]$wide),TRUE),"</section>"))),
"<h3>Shared tissues in the female and male runs</h3>",
"<p>The disjoint share uses genes called TSp in the same tissue in both sexes. Disjoint TSp sets are candidates for isoform usage follow-up. Tissue pairs identify genes for regulatory comparisons.</p>",
html_table(disp),"</html>")
writeLines(render,file.path(out,"Table_1_TransTEx.html"))
print(ta)
print(head(shared_order,6))
cat("Shared TSp genes across sexes:",gene_shared,"; same-tissue gene records:",nrow(both),
    "; disjoint:",sum(!both$same_tx),"\n")
