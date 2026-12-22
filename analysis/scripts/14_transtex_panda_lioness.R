# Rscript 14_transtex_panda_lioness.R RUNS OUTPUT INPUTS [prepare|prepare-all-tsp|extract|priors|fit] [comma-separated tissues] [pandaR|netZooPy]
# INPUTS contains GENCODE v47 GTF (or starts.tsv), ENCODE BED, and STRING v12 tables.
library(data.table)
args <- commandArgs(TRUE)
runs <- args[1]; out <- args[2]; inputs <- args[3]; mode <- args[4]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
tissue_set <- if (length(args)>=5L) strsplit(args[5L],",",fixed=TRUE)[[1L]] else c("Thyroid","Spleen")
stopifnot(length(tissue_set)>0,!anyDuplicated(tissue_set))
backend <- if (length(args)>=6L) match.arg(args[6L],c("pandaR","netZooPy")) else "pandaR"
if (mode %in% c("prepare","prepare-all-tsp")) {
    tex <- as.data.table(readRDS(file.path(runs,"TransTEx_GTEx_v11_transcripts_flat.rds")))
    starts_path <- file.path(inputs,"starts.tsv")
    if (!file.exists(starts_path)) {
        gtf <- file.path(inputs,"gencode.v47.annotation.gtf.gz")
        rows <- fread(cmd=paste("gzip -dc",shQuote(gtf),"| awk -F '\t' '$3==\"transcript\"'"),
                      header=FALSE,sep="\t",quote="",select=c(1L,4L,5L,7L,9L),
                      col.names=c("chrom","start","end","strand","attributes"))
        field <- function(key) sub(paste0('.*(?:^|[ ;])',key,' "([^"]+)".*'),'\\1',
                                   rows$attributes,perl=TRUE)
        starts <- rows[,.(transcript_id=field("transcript_id"),gene_id=field("gene_id"),
                          gene_symbol=field("gene_name"),chrom,strand,tss=ifelse(strand=="+",start,end))]
    } else {
        starts <- fread(starts_path)
    }
    starts[,promoter:=paste(gene_id,chrom,strand,tss,sep=":")]
    setkey(starts,transcript_id)
    tex[starts,on="transcript_id",promoter:=i.promoter]
    assigned <- function(x,tissue) grepl(paste0("(^|; *)",tissue,"(;|$)"),x) & !is.na(x)
    panels <- list()
    for(tissue in tissue_set) {
        d <- tex[,.(gene_id,gene_symbol,transcript_id,promoter,
            male=get("Male / classification"),female=get("Female / classification"),
            male_tissue=assigned(get("Male / tissue_set"),tissue),
            female_tissue=assigned(get("Female / tissue_set"),tissue),
            mean_tpm=get(paste("Pooled shared / Mean TPM /",tissue)))]
        d <- d[mean_tpm>=.1 & !is.na(promoter)]
        # Both targets and controls require two expressed, distinct promoters.
        secondary <- d[male==female][order(-mean_tpm,transcript_id)]
        used <- character()
        if (mode=="prepare-all-tsp") {
            # Cover all shared tissues with a balanced, tractable promoter panel.
            # Unique refers to a same-tissue TSp call in one sex run.
            d[, `:=`(m_tsp=male=="TSp" & male_tissue,f_tsp=female=="TSp" & female_tissue)]
            for (group in c("Shared TSp","Male only TSp","Female only TSp")) {
                selected <- switch(group,"Shared TSp"=d[m_tsp & f_tsp],
                    "Male only TSp"=d[m_tsp & !f_tsp],"Female only TSp"=d[f_tsp & !m_tsp])
                selected <- merge(selected,secondary[,.(gene_id,sibling=transcript_id,
                    sibling_promoter=promoter,sibling_tpm=mean_tpm)],by="gene_id",allow.cartesian=TRUE)
                selected <- selected[promoter!=sibling_promoter][
                    order(-mean_tpm,-sibling_tpm,transcript_id,sibling)]
                selected <- head(unique(selected,by="gene_id"),8L)
                if (nrow(selected)) panels[[paste(tissue,group)]] <- selected[,
                    `:=`(tissue=tissue,group=group,role=ifelse(group=="Shared TSp","Control","Candidate"))]
            }
            next
        }
        for(cl in c("TSp","TEn")) {
            candidates <- d[(male==cl & male_tissue & female=="Low") |
                            (female==cl & female_tissue & male=="Low")]
            setorder(candidates,-mean_tpm,transcript_id)
            candidates <- unique(candidates,by="gene_id")
            cand <- merge(candidates,secondary[,.(gene_id,sibling=transcript_id,sibling_promoter=promoter)],
                          by="gene_id",allow.cartesian=TRUE)
            cand <- cand[promoter!=sibling_promoter & !gene_id %in% used]
            setorder(cand,-mean_tpm,transcript_id)
            cand <- head(unique(cand,by="gene_id"),14L)
            used <- union(used,cand$gene_id)
            pool <- secondary[male==cl & female==cl & male_tissue & female_tissue &
                              !gene_id %in% candidates$gene_id]
            pool <- unique(pool,by="gene_id")
            ctrl <- merge(pool,secondary[,.(gene_id,sibling=transcript_id,sibling_promoter=promoter)],
                          by="gene_id",allow.cartesian=TRUE)
            ctrl <- unique(ctrl[promoter!=sibling_promoter],by="gene_id")
            selected <- integer()
            for (anchor in cand$mean_tpm) {
                eligible <- which(!ctrl$gene_id %in% used)
                if(length(eligible)) {
                    j <- eligible[which.min(abs(log1p(ctrl$mean_tpm[eligible])-log1p(anchor)))]
                    selected <- c(selected,j)
                    used <- c(used,ctrl$gene_id[j])
                }
            }
            panels[[paste(tissue,cl,"target")]] <- cand[, `:=`(tissue=tissue,group=paste(cl,"Low",sep=" / "),role="Candidate")]
            panels[[paste(tissue,cl,"control")]] <- ctrl[selected][, `:=`(tissue=tissue,group=paste("Stable",cl),role="Control")]
        }
    }
    panel <- rbindlist(panels)
    if (mode=="prepare") stopifnot(all(vapply(tissue_set,function(t) length(unique(panel[tissue==t,group]))==4L,logical(1))))
    fwrite(panel,file.path(out,"network_candidate_pairs.csv"))
    members <- starts[promoter %in% union(panel$promoter,panel$sibling_promoter)]
    fwrite(members,file.path(out,"network_promoter_members.csv"))
    writeLines(members$transcript_id,file.path(out,"extract_ids.txt"))
    print(panel[,.N,by=.(tissue,group)])
}

# Extract only the selected full TPM rows. The saved TSV can be reused for fitting.
if (mode=="extract") {
    source <- Sys.glob(file.path(dirname(runs),"tpm","*v11*transcripts_tpm.txt.gz"))
    stopifnot(length(source)==1L)
    keys <- readLines(file.path(out,"extract_ids.txt"))
    input <- gzfile(source,"rt")
    output <- file(file.path(out,"selected_transcript_tpm.tsv"),"wt")
    writeLines(readLines(input,n=1L),output)
    found <- 0L
    repeat {
        lines <- readLines(input,n=256L)
        if (!length(lines)) break
        ids <- substr(lines,1L,regexpr("\t",lines,fixed=TRUE,useBytes=TRUE)-1L)
        selected <- ids %in% keys
        if (any(selected)) writeLines(lines[selected],output)
        found <- found+sum(selected)
    }
    close(input); close(output)
    stopifnot(found==length(keys))
}

# Construct binding and physical-interaction priors on the selected promoters.
if (mode=="priors") {
    members <- unique(fread(file.path(out,"network_promoter_members.csv")),
                      by="promoter")
    promoters <- members[,.(chrom,promoter,start=pmax(1L,tss-ifelse(strand=="+",750L,250L)),
                            end=tss+ifelse(strand=="+",250L,750L))]
    gzread <- function(path,...) fread(cmd=paste("gzip -dc",shQuote(file.path(inputs,path))),...)
    peaks <- gzread("encode_tf.bed.gz",sep="\t",header=FALSE,select=1:4,
                    col.names=c("chrom","start","end","TF"))
    peaks[,start:=start+1L] # BED start is zero-based, gtf TSS is one-based.
    setkey(promoters,chrom,start,end)
    hits <- foverlaps(peaks,promoters,nomatch=NULL,which=TRUE)
    prior <- unique(data.table(TF=peaks$TF[hits$xid],promoter=promoters$promoter[hits$yid],weight=1))
    ids <- gzread("string_info.gz",sep="\t",select=1:2,
                  col.names=c("protein","symbol"))[symbol %in% prior$TF]
    ppi <- gzread("string_ppi.gz",sep=" ",col.names=c("p1","p2","score"))[score>=400]
    ppi[, `:=`(tf1=ids$symbol[match(p1,ids$protein)],tf2=ids$symbol[match(p2,ids$protein)])]
    ppi <- ppi[!is.na(tf1)&!is.na(tf2)&tf1!=tf2,.(weight=max(score)/1000),by=.(tf1,tf2)]
    stopifnot(nrow(prior)>0,nrow(ppi)>0)
    fwrite(prior,file.path(out,"network_encode_prior.csv"))
    fwrite(ppi,file.path(out,"network_string_prior.csv"))
}

if (mode=="fit") {
    if (backend=="pandaR") stopifnot(requireNamespace("pandaR",quietly=TRUE))
    if(requireNamespace("RhpcBLASctl",quietly=TRUE)) RhpcBLASctl::blas_set_num_threads(1L)
    suppressPackageStartupMessages(library(limma))
    panel <- fread(file.path(out,"network_candidate_pairs.csv"))
    members <- fread(file.path(out,"network_promoter_members.csv"))
    prior <- fread(file.path(out,"network_encode_prior.csv"))
    ppi <- fread(file.path(out,"network_string_prior.csv"))
    pheno <- fread(file.path(runs,"results/1_classification/five_class","4_pooled_shared_phenotype.csv"))
    pheno <- pheno[SMTS %in% tissue_set]
    setorder(pheno,SMTS,SUBJID,-SMRIN,SAMPID)
    pheno <- unique(pheno,by=c("SMTS","SUBJID"))
    raw <- fread(file.path(out,"selected_transcript_tpm.tsv"),select=c("transcript_id",pheno$SAMPID))
    stopifnot(setequal(raw$transcript_id,members$transcript_id))
    promoter <- members$promoter[match(raw$transcript_id,members$transcript_id)]
    tpm <- as.matrix(raw[,!"transcript_id"]); rownames(tpm) <- raw$transcript_id
    promoter_tpm <- rowsum(tpm,promoter)
    all_edges <- all_usage <- all_coverage <- list()
    for (tissue in tissue_set) {
        tissue_name <- tissue
        pairs <- panel[tissue==tissue_name]
        samples <- pheno[SMTS==tissue]
        samples[,sex:=factor(ifelse(SEX==2L,"Female","Male"),levels=c("Male","Female"))]
        samples[,age:=factor(AGE)]
        X <- model.matrix(~sex+SMRIN+age,samples)
        promoters <- union(pairs$promoter,pairs$sibling_promoter)
        mat <- log2(promoter_tpm[promoters,samples$SAMPID,drop=FALSE]+1)
        # Fix the feature and TF universe before any leave-one-out fit.
        mat <- mat[apply(mat,1,function(z) all(vapply(seq_along(z),function(i) sd(z[-i])>0,logical(1)))),,drop=FALSE]
        binding <- prior[promoter %in% rownames(mat) & TF %in% union(ppi$tf1,ppi$tf2)]
        ranking <- binding[,.(targets=uniqueN(promoter)),by=TF][order(-targets,TF)]
        tf <- head(ranking$TF,60L)
        interactions <- ppi[tf1 %in% tf & tf2 %in% tf]
        tf <- intersect(tf,union(interactions$tf1,interactions$tf2))
        binding <- binding[TF %in% tf]
        mat <- mat[rownames(mat) %in% binding$promoter,,drop=FALSE]
        stopifnot(nrow(mat)>1,nrow(interactions)>0,qr(X)$rank==ncol(X))
        fit_panda <- function(expression) {
            fit <- suppressWarnings(pandaR::panda(as.data.frame(binding),as.data.frame(expression),
                as.data.frame(interactions),output="regulatory",edgelist=TRUE,mode="intersection"))
            as.data.table(fit@regNet)
        }
        n <- ncol(mat)
        if (backend=="pandaR") {
            full <- fit_panda(mat)
            tested <- full[Motif>0,.(TF,promoter=Gene,pooled_score=Score)]
            stopifnot(!anyDuplicated(tested[,.(TF,promoter)]))
            result <- parallel::mclapply(seq_len(n),function(i) {
                loo <- fit_panda(mat[,-i,drop=FALSE])
                val <- loo[tested,on=.(TF,Gene=promoter),Score]
                stopifnot(length(val)==nrow(tested),all(is.finite(val)))
                n*tested$pooled_score-(n-1L)*val
            },mc.cores=min(5L,as.integer(Sys.getenv("TRANSTEX_CORES","5"))))
            stopifnot(all(vapply(result,is.numeric,logical(1))))
            y <- do.call(cbind,result)
        } else {
            # Send precisely the same expression and prior inputs to the
            # official netZooPy PANDA and LIONESS APIs, keeping R for modeling.
            script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1L])
            worker <- file.path(dirname(script),"14_transtex_netzoo_backend.py")
            work <- tempfile("transtex_netzoo_")
            dir.create(work)
            fwrite(as.data.table(mat,keep.rownames="promoter"),
                   file.path(work,"expression.tsv"),sep="\t")
            fwrite(binding,file.path(work,"binding.tsv"),sep="\t",col.names=FALSE)
            fwrite(interactions,file.path(work,"ppi.tsv"),sep="\t",col.names=FALSE)
            python <- Sys.getenv("TRANSTEX_PYTHON","python3")
            status <- system2(python,shQuote(c(worker,work)))
            stopifnot(status==0)
            weights <- fread(file.path(work,"weights.csv"))
            tested <- weights[,.(TF,promoter,pooled_score)]
            stopifnot(!anyDuplicated(tested[,.(TF,promoter)]),
                      setequal(paste(tested$TF,tested$promoter),paste(binding$TF,binding$promoter)),
                      all(samples$SAMPID %in% names(weights)))
            donor_ids <- samples$SAMPID
            y <- as.matrix(weights[,..donor_ids])
            stopifnot(all(is.finite(y)))
            unlink(work,recursive=TRUE)
        }
        colnames(y) <- samples$SAMPID
        model <- eBayes(lmFit(y,X),robust=TRUE)
        st <- as.data.table(topTable(model,coef="sexFemale",number=Inf,sort.by="none"))
        tested[, `:=`(tissue=tissue,delta=st$logFC,P=st$P.Value)]
        all_edges[[tissue]] <- tested
        # Store source edge estimates to make the contrast auditable.
        fwrite(cbind(tested[,.(TF,promoter)],as.data.table(y)),
               file.path(out,paste0("lioness_",tissue,"_sample_edge_weights.csv.gz")),compress="gzip")
        fwrite(samples[,.(SAMPID,SUBJID,sex,SMRIN,AGE)],
               file.path(out,paste0("lioness_",tissue,"_design.csv")))
        coverage <- pairs[,.(gene_id,gene_symbol,transcript_id,promoter,sibling,sibling_promoter,group,role)]
        coverage[,eligible:=promoter %in% tested$promoter & sibling_promoter %in% tested$promoter]
        coverage[,tissue:=tissue]
        all_coverage[[tissue]] <- coverage
        usage <- rbindlist(lapply(seq_len(nrow(pairs)),function(i) {
            a <- tpm[pairs$transcript_id[i],samples$SAMPID]
            b <- tpm[pairs$sibling[i],samples$SAMPID]
            data.table(tissue=tissue,gene_id=pairs$gene_id[i],gene_symbol=pairs$gene_symbol[i],
                transcript_id=pairs$transcript_id[i],sibling=pairs$sibling[i],sex=samples$sex,
                sample=samples$SAMPID,group=pairs$group[i],
                first_isoform_fraction=ifelse(a+b>0,a/(a+b),NA_real_))
        }))
        all_usage[[tissue]] <- usage
        message(tissue,": ",n," donors, ",nrow(tested)," binding-supported edges")
    }
    edges <- rbindlist(all_edges)
    edges[, FDR:=p.adjust(P,"BH")]
    fwrite(edges,file.path(out,"lioness_differential_edges.csv"))
    fwrite(rbindlist(all_usage),file.path(out,"candidate_pair_usage.csv"))
    fwrite(rbindlist(all_coverage),file.path(out,"network_tested_pair_coverage.csv"))
}
