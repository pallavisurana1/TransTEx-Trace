# Usage: Rscript 18_transtex_testis_candidates.R GTEX OUTPUT [GENCODE_STARTS_TSV]
library(data.table)
library(readxl)
a <- commandArgs(TRUE)
root <- a[1]; out <- a[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
x <- as.data.table(readRDS(file.path(root,"runs","TransTEx_GTEx_v11_transcripts_flat.rds")))
setnames(x,c("Overall / classification","Overall / tissue_set","Overall / peak_mean_TPM"),
    c("class","tissue","peak_tpm"))
testis <- x[class=="TSp" & tissue=="Testis",
    .(gene_id,gene_symbol,transcript_id,transcript_biotype,peak_tpm)]
tpm_cols <- grep("^Overall / Mean TPM / ",names(x),value=TRUE)
tpm_testis <- "Overall / Mean TPM / Testis"
non_testis <- setdiff(tpm_cols,tpm_testis)
abundance <- x[match(testis$transcript_id,transcript_id)]
normal <- as.matrix(abundance[,..non_testis])
normal[!is.finite(normal)] <- -Inf
top <- max.col(normal,ties.method="first")
testis[, `:=`(testis_mean_tpm=abundance[[tpm_testis]],
    max_non_testis_tpm=normal[cbind(seq_len(.N),top)],
    max_non_testis_tissue=sub("^Overall / Mean TPM / ","",non_testis[top]))]
testis[,testis_to_max_other_ratio:=testis_mean_tpm/pmax(max_non_testis_tpm,.1)]
other <- x[gene_id %chin% testis$gene_id,
    .(gene_id,sibling=transcript_id,sibling_class=class,sibling_tissue=tissue)]
families <- merge(testis[,.(gene_id,transcript_id)],other,by="gene_id",allow.cartesian=TRUE)[transcript_id!=sibling]
summary <- families[,.(anchor_transcripts=uniqueN(transcript_id),anchor_genes=uniqueN(gene_id),
    sibling_transcripts=uniqueN(sibling)),by=sibling_class]
fwrite(summary,file.path(out,"testis_sibling_classes.csv"))
fwrite(families,file.path(out,"testis_sibling_transcript_map.csv.gz"),compress="gzip")
broad <- families[sibling_class=="Wide",.(wide_siblings=uniqueN(sibling)),by=transcript_id]
testis <- merge(testis,broad,by="transcript_id",all.x=TRUE)
testis[is.na(wide_siblings),wide_siblings:=0L]
# Match unversioned ENST identifiers to protein evidence and retain the
# GTEx versioned transcript IDs so assay design can use the release sequence.
prot <- Sys.glob(file.path(root,"proteomics","*S5*"))
p <- as.data.table(read_excel(prot,sheet=3))
f <- as.data.table(read_excel(prot,sheet=7))
testis[,ENST:=sub("\\..*$","",transcript_id)]
testis[,protein_detected:=ENST %chin% p$ensembl_enst]
testis[,protein_enrichment_table:=ENST %chin% f[[1L]]]
if (length(a)>=3) {
    starts <- fread(a[3])
    starts[,start_key:=paste(chrom,strand,tss)]
    key <- setNames(starts$start_key,starts$transcript_id)
    distinct <- families[sibling_class=="Wide" & !is.na(key[transcript_id]) &
        !is.na(key[sibling]) & key[transcript_id]!=key[sibling],unique(transcript_id)]
    testis[,distinct_start_from_wide:=transcript_id %chin% distinct]
}
setorder(testis,-protein_enrichment_table,-protein_detected,-peak_tpm,-wide_siblings)
fwrite(testis,file.path(out,"testis_tsp_candidates.csv"))
fwrite(testis[wide_siblings>0 & protein_detected],file.path(out,"testis_protein_supported_shortlist.csv"))
cat("Testis TSp",nrow(testis),"transcripts",uniqueN(testis$gene_id),"genes\n")
print(testis[,.(transcripts=.N,genes=uniqueN(gene_id)),by=.(has_wide=wide_siblings>0,protein_detected)])
