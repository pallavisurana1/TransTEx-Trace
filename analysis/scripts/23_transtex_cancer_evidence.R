# Usage: Rscript 23_transtex_cancer_evidence.R RUNS CANCER_SUPPLEMENT_XLSX FIGURE2_HITS_CSV OUTPUT
library(data.table)
library(readxl)
a <- commandArgs(TRUE)
dir.create(a[4],recursive=TRUE,showWarnings=FALSE)
strip <- function(x) sub("\\..*$","",x)
iso <- as.data.table(read_excel(a[2],"Supplemental Table 3",skip=1))
gene <- as.data.table(read_excel(a[2],"Supplemental Table 4",skip=1))
coloc <- as.data.table(read_excel(a[2],"Supplemental Table 8",skip=1))
auto <- fread(a[3])[,.(gene_id,gene_symbol,transcript_id,tissue,source="Autosomal edgeR")]
testis <- fread(file.path(a[1],"results/5_cancer_crossref/testis_candidates","testis_protein_supported_shortlist.csv"))[
    testis_mean_tpm>=10 & max_non_testis_tpm<.1,
    .(gene_id,gene_symbol,transcript_id,tissue="Testis",source="Testis shortlist")]
k <- fread(file.path(a[1],"results/4_usage_edger/dtu_blood_breast","dtu_transcript_tests.csv"))[
    stage_transcript<=.05,.(gene_id,gene_symbol="KRT15",transcript_id=feature_id,tissue,source="Breast stageR")]
d <- unique(rbindlist(list(auto,testis,k)))
d[, `:=`(gene_key=strip(gene_id),transcript_key=strip(transcript_id))]
iso[, `:=`(gene_key=strip(Gene),transcript_key=strip(Transcript))]
gene[,gene_key:=strip(Gene)]
coloc[, `:=`(gene_key=strip(Gene),transcript_key=strip(Transcript))]
d[, `:=`(exact_version_isoTWAS=sum(iso$Transcript==transcript_id,na.rm=TRUE),
    stable_id_isoTWAS=sum(iso$transcript_key==transcript_key,na.rm=TRUE),
    other_isoforms_isoTWAS=uniqueN(iso[gene_key==.BY$gene_key & transcript_key!=.BY$transcript_key,Transcript]),
    gene_TWAS=sum(gene$gene_key==gene_key,na.rm=TRUE),
    stable_id_colocalization=sum(coloc$transcript_key==transcript_key & coloc$Method=="Isoform",na.rm=TRUE)),
    by=.(transcript_id,transcript_key,gene_key)]
# Provide the complete source rows for candidate genes. Exact-version and
# stable-ID-only matches are separate because annotation changes can matter.
fwrite(d,file.path(a[4],"candidate_cancer_evidence.csv"))
fwrite(merge(d,iso,by="gene_key",allow.cartesian=TRUE)[,
    match_level:=fcase(transcript_id==Transcript,"Exact version",
        transcript_key.x==transcript_key.y,"Stable ID",default="Other isoform")],
    file.path(a[4],"cancer_isoTWAS_candidate_gene_rows.csv"))
fwrite(merge(d,gene,by="gene_key",allow.cartesian=TRUE),file.path(a[4],"cancer_TWAS_gene_rows.csv"))
fwrite(merge(d,coloc,by="gene_key",allow.cartesian=TRUE),file.path(a[4],"cancer_colocalization_gene_rows.csv"))
