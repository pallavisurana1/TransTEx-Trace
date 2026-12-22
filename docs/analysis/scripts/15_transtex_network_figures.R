# Usage: Rscript 15_transtex_network_figures.R NETWORK_RESULTS OUTPUT [ADDITIONAL_NETWORK_RESULTS] [PANDAR_REFERENCE_RESULTS]
# Summarize the saved PANDA–LIONESS networks without refitting them.
library(data.table)
source(file.path(dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]))),"figure_theme.R"))
library(ggplot2)
library(limma)
args <- commandArgs(TRUE)
input <- args[1]
out <- args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
pairs <- fread(file.path(input,"network_candidate_pairs.csv"))
edges <- fread(file.path(input,"lioness_differential_edges.csv"))
focus <- c(Thyroid="Male",Spleen="Female")
original_tissues <- names(focus)
network_dir <- setNames(rep(input,length(focus)),names(focus))
if (length(args)>=3L) {
    # Rank by concordant calls in the same tissue, using Figure 1E counts.
    counts <- fread(file.path(dirname(input),"2_fig1_class_overlap","figure1e_unique_tsp_site_counts.csv"))
    counts[,shared:=total_tsp-transcripts]
    stopifnot(all(counts[,uniqueN(shared)==1L,by=tissue]$V1))
    selection <- unique(counts[,.(tissue,shared)])[order(-shared,tissue)][1:5]
    stopifnot(all(original_tissues %chin% selection$tissue))
    # Preserve the requested contrasts in thyroid and spleen. For each
    # added tissue, orient the test to the sex with more unique TSp calls.
    leading <- counts[order(-transcripts,group),.SD[1L],by=tissue]
    leading <- merge(selection,leading[,.(tissue,index_sex=sub(" only$","",group))],by="tissue")
    additions <- leading[!tissue %chin% original_tissues]
    focus <- c(focus,setNames(additions$index_sex,additions$tissue))
    network_dir <- c(network_dir,setNames(rep(args[3L],nrow(additions)),additions$tissue))
    pairs <- rbindlist(list(pairs,fread(file.path(args[3L],"network_candidate_pairs.csv"))))
    stopifnot(setequal(unique(pairs$tissue),names(focus)))
    leading[tissue %chin% original_tissues,index_sex:=focus[tissue]]
    fwrite(leading[order(-shared,tissue)],file.path(out,"figure2a_tissue_selection.csv"))
}
roles <- c("Sex-unique TSp","Stable TSp control")
palette <- setNames(c("#327B87","#8291A4"),roles)

save_panel <- function(plot,name,w,h) {
    ggsave(file.path(out,paste0(name,".pdf")),plot,width=w,height=h,device=grDevices::pdf)
    ggsave(file.path(out,paste0(name,".png")),plot,width=w,height=h,dpi=TX_DPI,bg="white")
}
plot_theme <- tx_theme("minimal")+theme(plot.title=element_text(face="bold"),
    legend.position="bottom",panel.grid.minor=element_blank())

# Fit the same age and RIN covariates as the edge model. Coefficients are
# oriented toward the sex with the unique TSp call in each tissue.
fit_score <- function(y,X) {
    fit <- lmFit(y,X)
    est <- fit$coefficients[,2]
    se <- fit$stdev.unscaled[,2]*fit$sigma
    ci <- qt(.975,fit$df.residual)*se
    data.table(delta=est,lower=est-ci,upper=est+ci,
        p=2*pt(-abs(est/se),fit$df.residual))
}

pair_output <- tf_output <- tf_pair_output <- coverage_output <- list()
for (site in names(focus)) {
    index_sex <- focus[[site]]
    cohort <- pairs[tissue==site & (group=="Stable TSp" |
        (group=="TSp / Low" & if(index_sex=="Male") male=="TSp" else female=="TSp"))]
    cohort[,category:=ifelse(role=="Candidate",roles[1],roles[2])]
    weights <- fread(cmd=paste("gzip -dc",shQuote(file.path(network_dir[[site]],
        paste0("lioness_",site,"_sample_edge_weights.csv.gz")))))
    design <- fread(file.path(network_dir[[site]],paste0("lioness_",site,"_design.csv")))
    design[,sex:=factor(sex,levels=c(setdiff(c("Male","Female"),index_sex),index_sex))]
    X <- model.matrix(~sex+SMRIN+factor(AGE),design)
    stopifnot(!anyDuplicated(design$SUBJID),all(design$SAMPID %in% names(weights)))
    ids <- design$SAMPID
    w <- as.matrix(weights[,..ids])
    keys <- weights[,.(TF,promoter,row=.I)]
    # Use the same TF on both promoters at a locus so TF composition does
    # not drive the promoter difference. Every eligible locus gets one vote.
    target <- merge(cohort,keys,by="promoter",allow.cartesian=TRUE)
    sibling <- keys[,.(TF,sibling_promoter=promoter,sibling_row=row)]
    common <- merge(target,sibling,by=c("TF","sibling_promoter"))
    stopifnot(nrow(common)>0)
    common[,score_row:=.I]
    y <- w[common$row,,drop=FALSE]-w[common$sibling_row,,drop=FALSE]
    tf_pair_output[[site]] <- cbind(common[,.(tissue,gene_id,gene_symbol,transcript_id,
        sibling,promoter,sibling_promoter,category,TF)],fit_score(y,X))

    locus <- common[,.(score_rows=list(score_row),shared_TFs=.N),by=.(transcript_id)]
    locus_y <- do.call(rbind,lapply(locus$score_rows,function(i) colMeans(y[i,,drop=FALSE])))
    scores <- cbind(locus[,.(transcript_id,shared_TFs)],fit_score(locus_y,X))
    pair_output[[site]] <- merge(cohort,scores,by="transcript_id",all.x=TRUE)
    coverage_output[[site]] <- pair_output[[site]][,.(selected_loci=.N,
        shared_tf_loci=sum(!is.na(shared_TFs)),donors=nrow(design),
        male_donors=sum(design$sex=="Male"),female_donors=sum(design$sex=="Female")),
        by=.(tissue,category)]

    # Differential targeting across loci per TF. Compare the candidate mean
    # with the stable-control mean within each donor before regression.
    by_tf <- split(seq_len(nrow(common)),common$TF)
    tf_output[[site]] <- rbindlist(lapply(names(by_tf),function(tf) {
        i <- by_tf[[tf]]
        a <- i[common$category[i]==roles[1]]
        b <- i[common$category[i]==roles[2]]
        if (min(length(a),length(b))<2L) return(NULL)
        z <- matrix(colMeans(y[a,,drop=FALSE])-colMeans(y[b,,drop=FALSE]),nrow=1)
        # Sensitivity to a single influential locus in either group.
        leave_one_out <- c(lapply(a,function(j)
            colMeans(y[setdiff(a,j),,drop=FALSE])-colMeans(y[b,,drop=FALSE])),
            lapply(b,function(j)
            colMeans(y[a,,drop=FALSE])-colMeans(y[setdiff(b,j),,drop=FALSE])))
        sensitivity <- fit_score(do.call(rbind,leave_one_out),X)$delta
        cbind(data.table(tissue=site,TF=tf,candidate_loci=length(a),control_loci=length(b),
            leave_one_locus_min=min(sensitivity),leave_one_locus_max=max(sensitivity)),
            fit_score(z,X))
    }))
}
loci <- rbindlist(pair_output[original_tissues])
loci[, FDR:=p.adjust(p,"BH")]
fwrite(loci,file.path(out,"figure1g_locus_targeting.csv"))
plotted <- copy(loci[!is.na(delta)])
plotted[,category:=factor(category,levels=roles)]
plotted[,panel:=factor(paste(tissue,paste0(focus[tissue],"-unique"),sep=" | "),
    levels=c("Thyroid | Male-unique","Spleen | Female-unique"))]
plotted[,count_label:=paste0(as.character(category)," (n=",.N,")"),by=.(panel,category)]
fig_g <- ggplot(plotted,aes(delta,category,color=category))+
    geom_vline(xintercept=0,color="#A1ACB8",linetype=2)+
    geom_point(position=position_jitter(height=.10,width=0,seed=91),alpha=.78,size=3.4)+
    stat_summary(fun=median,geom="point",shape=18,size=5.5,color="#202631")+
    geom_text(data=unique(plotted[,.(panel,category,count_label)]),
        aes(x=-Inf,y=category,label=count_label),inherit.aes=FALSE,hjust=-.04,vjust=-1.35,size=TX_LAB,fontface="bold")+
    facet_grid(~panel)+scale_color_manual(values=palette,guide="none")+
    scale_x_continuous(expand=expansion(mult=c(.08,.08)))+
    scale_y_discrete(limits=rev(roles),labels=NULL,expand=expansion(add=.48))+
    labs(title="Promoter targeting of sex-unique TSp isoforms and stable controls",
        x="Sex difference in LIONESS targeting of the TSp promoter relative to its sibling",y=NULL)+
    plot_theme+theme(panel.grid.major.y=element_blank())
save_panel(fig_g,"figure1f_unique_tsp_sibling_targeting",9.4,3.9)

fwrite(rbindlist(coverage_output),file.path(out,"figure2a_network_coverage.csv"))
tf <- rbindlist(tf_output)
tf[,FDR:=p.adjust(p,"BH")]
fwrite(tf,file.path(out,"figure2a_tf_targeting_contrasts.csv"))
# Select five TFs per tissue by nominal P. BH FDR remains computed on
# every eligible tissue–TF contrast, before selecting rows to plot.
top <- tf[order(p,TF),head(.SD,5L),by=tissue]
top[,tissue:=factor(tissue,levels=intersect(c("Brain","Muscle","Thyroid","Nerve","Spleen"),unique(tissue)))]
setorder(top,tissue,p,TF)
top[,label:=factor(paste(tissue,TF,sep=":"),levels=rev(paste(tissue,TF,sep=":")))]
top[,stats:=sprintf("%+.2f   |   %s   |   %.3f",delta,
    formatC(p,digits=2,format="g"),FDR)]
fwrite(top,file.path(out,"figure2a_exploratory_top_tf_contrasts.csv"))
axis_range <- range(top$lower,top$upper,0)
right <- max(axis_range)
width <- diff(axis_range)
fig_a <- ggplot(top,aes(delta,label,color=tissue))+
    geom_vline(xintercept=0,color="#A1ACB8",linetype=2)+
    geom_segment(aes(x=lower,xend=upper,yend=label),linewidth=.9)+geom_point(size=3.4)+
    geom_text(aes(x=right+.42*width,label=stats),color="#222B35",size=TX_LAB*.9,fontface="bold",family="mono")+
    facet_grid(tissue~.,scales="free_y",space="free_y")+
    scale_y_discrete(labels=function(x) sub("^[^:]+:","",x))+
    scale_x_continuous(limits=c(axis_range[1]-.04*width,right+.74*width),
        breaks=function(x) pretty(axis_range,6)[pretty(axis_range,6)<=right])+
    scale_color_manual(values=c(Brain="#486EA1",Muscle="#A76A40",Thyroid="#327B87",
        Nerve="#72679D",Spleen="#996180"),guide="none")+
    labs(title="Exploratory TF targeting contrasts across five tissues",
        x="Sex contrast at unique TSp loci minus the contrast at stable control loci",y=NULL)+
    plot_theme+theme(panel.grid.major.y=element_blank())
save_panel(fig_a,"figure2a_tf_targeting_contrasts",9.4,8.2)

# Figure 2B is a descriptive subnetwork. Rank candidate loci by the absolute
# promoter difference and require a visible separation between exact TSSs.
tf_pairs <- rbindlist(tf_pair_output[original_tissues])
fwrite(tf_pairs,file.path(out,"figure2b_within_locus_tf_contrasts.csv"))
loci[, tss_distance:=abs(as.numeric(sub(".*:","",promoter))-
                             as.numeric(sub(".*:","",sibling_promoter)))]
examples <- loci[category==roles[1] & shared_TFs>=2 & tss_distance>=250][
    order(-abs(delta),transcript_id),head(.SD,1L),by=tissue]
subnet <- merge(tf_pairs,examples[,.(tissue,transcript_id)],by=c("tissue","transcript_id"))[
    order(-abs(delta),TF),head(.SD,5L),by=tissue]
stopifnot(setequal(unique(subnet$tissue),original_tissues))
draw <- rbindlist(list(subnet[,.(tissue,TF,gene_symbol,endpoint="TSp promoter",promoter)],
    subnet[,.(tissue,TF,gene_symbol,endpoint="Sibling promoter",promoter=sibling_promoter)]))
draw <- merge(draw,edges[,.(tissue,TF,promoter,edge_delta=delta,edge_FDR=FDR)],
    by=c("tissue","TF","promoter"))
draw[,edge_delta:=edge_delta*ifelse(tissue=="Thyroid",-1,1)]
fwrite(draw,file.path(out,"figure2b_example_network_edges.csv"))
draw[, panel:=paste(tissue,gene_symbol,sep=" | ")]
draw[, y:=match(TF,sort(unique(TF))),by=panel]
draw[, endpoint_y:=ifelse(endpoint=="TSp promoter",3.8,1.5)]
fig_b <- ggplot(draw)+
    geom_segment(aes(x=.15,y=y,xend=.76,yend=endpoint_y,color=edge_delta),linewidth=1.15,
        arrow=grid::arrow(length=grid::unit(1.5,"mm"),type="closed"))+
    geom_label(data=unique(draw[,.(panel,TF,y)]),aes(x=.10,y=y,label=TF),hjust=1,size=TX_LAB*.9,fontface="bold")+
    geom_label(data=unique(draw[,.(panel,endpoint,endpoint_y)]),
        aes(x=.78,y=endpoint_y,label=endpoint),hjust=0,size=TX_LAB*.9,fontface="bold")+
    facet_grid(~panel)+scale_x_continuous(limits=c(-.12,1.35))+
    scale_y_continuous(limits=c(.55,5.6))+
    scale_color_gradient2(low="#885387",mid="#AAB3BE",high="#157B81",
        name="Fitted sex difference in edge weight")+
    labs(title="TF networks at two sex-unique TSp loci")+
    tx_theme("void")+theme(legend.position="bottom",strip.text=element_text(face="bold"),
        plot.title=element_text(face="bold"),plot.margin=margin(2,6,2,6))
save_panel(fig_b,"figure2b_example_promoter_networks",9.6,3.8)

# Optional fourth argument points to the pandaR Figure 1 results folder.
# Match identical edge and TF identifiers before comparing implementations.
if (length(args)>=4L) {
    reference <- args[4L]
    old <- fread(file.path(reference,"figure2a_tf_targeting_contrasts.csv"))
    paired <- merge(old,tf,by=c("tissue","TF"),suffixes=c("_pandaR","_netZooPy"))
    fwrite(paired,file.path(out,"netzoopy_tf_contrast_comparison.csv"))

    read_edges <- function(base,additional) rbindlist(lapply(c(base,additional),function(d)
        fread(file.path(d,"lioness_differential_edges.csv"))))
    old_edges <- read_edges(reference,file.path(reference,"network_additional_tissues"))
    new_edges <- read_edges(input,args[3L])
    joined <- merge(old_edges,new_edges,by=c("tissue","TF","promoter"),
                    suffixes=c("_pandaR","_netZooPy"))
    stopifnot(nrow(joined)==nrow(old_edges),nrow(joined)==nrow(new_edges))
    edge_summary <- joined[,.(matched_edges=.N,
        pooled_score_spearman=cor(pooled_score_pandaR,pooled_score_netZooPy,method="spearman"),
        edge_contrast_spearman=cor(delta_pandaR,delta_netZooPy,method="spearman")),by=tissue]
    tf_summary <- paired[,.(matched_tf_tests=.N,
        tf_contrast_spearman=cor(delta_pandaR,delta_netZooPy,method="spearman"),
        same_tf_direction=mean(sign(delta_pandaR)==sign(delta_netZooPy))),by=tissue]
    fwrite(merge(edge_summary,tf_summary,by="tissue"),
        file.path(out,"netzoopy_backend_agreement.csv"))
}

# Assemble Figure 2 when the expanded 18-tissue results are available.
expanded_file <- file.path(input,"all_tsp","tf_hits_in_both_backends.csv")
if (file.exists(expanded_file)) {
    library(patchwork)
    supported <- fread(expanded_file)[order(delta_netZooPy)]
    supported[,label:=factor(paste(tissue,TF,sep=" | "),levels=paste(tissue,TF,sep=" | "))]
    fig_c <- ggplot(supported,aes(delta_netZooPy,label))+
        geom_vline(xintercept=0,linetype=2,colour="#A1ACB8")+
        geom_segment(aes(x=lower_netZooPy,xend=upper_netZooPy,yend=label),colour="#327B87")+
        geom_point(colour="#327B87",size=3.4)+
        labs(title="Sex differences in female-only TSp loci",
             x="Female minus male targeting contrast",y=NULL)+plot_theme
    validation <- fread(file.path(input,"netzoopy","netzoopy_backend_agreement.csv"))
    fig_d <- ggplot(validation,aes(tf_contrast_spearman,reorder(tissue,tf_contrast_spearman)))+
        geom_segment(aes(x=.94,xend=tf_contrast_spearman,
            yend=reorder(tissue,tf_contrast_spearman)),colour="#AAB9C8")+
        geom_point(size=3.4,colour="#486EA1")+
        scale_x_continuous(limits=c(.94,1.005),breaks=c(.94,.96,.98,1))+
        labs(title="Agreement between network implementations",
             x="Spearman correlation of TF effects",y=NULL)+plot_theme
    tag <- function(p,letter) p+labs(tag=letter)+
        theme(plot.tag=element_text(face="bold",size=TX_BASE+4),plot.margin=margin(2,4,2,4))
    plate <- wrap_plots(wrap_elements(full=tag(fig_a,"A")),
        wrap_elements(full=tag(fig_b,"B")),
        wrap_elements(full=tag(fig_c,"C") | tag(fig_d,"D")),
        ncol=1,heights=c(2.05,1,.94))
    # Panel E shows the complete 5% FDR hit set from the 18-tissue
    # sex-only edgeR screen. Join on exact release-specific ENST IDs.
    usage_file <- file.path(dirname(input),"4_usage_edger","autosomal_followup",
        "significant_tsp_usage.csv")
    if (file.exists(usage_file)) {
        usage <- fread(usage_file)
        annotation_file <- file.path(dirname(dirname(input)),"TransTEx_GTEx_v11_transcripts_flat.rds")
        annotation <- readRDS(annotation_file)
        ix <- match(usage$transcript_id,annotation$transcript_id)
        stopifnot(!anyNA(ix),identical(usage$gene_id,as.character(annotation$gene_id[ix])))
        usage[,gene_symbol:=as.character(annotation$gene_symbol[ix])]
        stopifnot(all(nzchar(usage$gene_symbol)),!anyNA(usage$gene_symbol))
        rm(annotation)
        setorder(usage,TSp_FDR,P.Value)
        fwrite(usage,file.path(out,"figure2e_autosomal_annotated_hits.csv"))
        usage[,label:=factor(paste(tissue,gene_symbol,transcript_id,sep="  |  "),
            levels=rev(paste(tissue,gene_symbol,transcript_id,sep="  |  ")))]
        usage[,fdr_label:=formatC(TSp_FDR,format="e",digits=2)]
        span <- diff(range(usage$logFC,0))
        right <- max(usage$logFC,0)
        fig_e <- ggplot(usage,aes(logFC,label,colour=group))+
            geom_vline(xintercept=0,colour="grey65",linetype=2)+
            geom_segment(aes(x=0,xend=logFC,yend=label),linewidth=.8)+
            geom_point(size=3.2)+
            geom_text(aes(x=right+.18*span,label=fdr_label),colour="#222B35",size=TX_LAB*.85,fontface="bold")+
            scale_x_continuous(limits=c(min(usage$logFC,0)-.04*span,right+.32*span),
                breaks=function(x) pretty(range(usage$logFC,0),5))+
            scale_colour_manual(values=c("Male only"="#486EA1","Female only"="#996180","Shared"="#327B87"))+
            labs(title="Autosomal TSp usage",
                x="Female vs male relative log2 fold change",y=NULL,colour=NULL)+
            plot_theme+theme(panel.grid.major.y=element_blank())
        # Panel F uses one prespecified representative sibling per hit.
        sibling_file <- file.path(dirname(usage_file),"edger_hit_siblings_plotted.csv")
        siblings <- fread(sibling_file)
        siblings[,label:=paste(tissue,gene_symbol,sep=" | ")]
        usage_pair <- melt(siblings[,.(label,evidence,Anchor=anchor_change_pp,Sibling=change_pp)],
            id.vars=c("label","evidence"),variable.name="isoform",value.name="change")
        fig_f <- ggplot(usage_pair,aes(change,reorder(label,change),colour=isoform))+
            geom_vline(xintercept=0,linetype=2,colour="grey65")+
            geom_line(aes(group=label),colour="grey75",na.rm=TRUE)+
            geom_point(aes(shape=evidence),size=3.4)+
            scale_colour_manual(values=c(Anchor="#327B87",Sibling="#996180"))+
            labs(title="Autosomal sibling usage",
                 x="Female minus male usage (pp)",y=NULL,colour=NULL,shape=NULL)+
            plot_theme+theme(legend.box="vertical",panel.grid.major.y=element_blank())
        plate <- wrap_plots(wrap_elements(full=tag(fig_a,"A")),
            wrap_elements(full=tag(fig_b,"B")),
            wrap_elements(full=tag(fig_c,"C") | tag(fig_d,"D")),
            wrap_elements(full=wrap_plots(tag(fig_e,"E"),tag(fig_f,"F"),widths=c(1.16,1))),
            ncol=1,heights=c(2,1,.95,1.55))
        save_panel(plate,"figure2_compiled",12,17.5)
        save_panel(fig_f,"figure2f_autosomal_siblings",8,5)
        save_panel(fig_e,"figure2e_autosomal_edger",9.5,5)
    } else {
        save_panel(plate,"figure2_compiled",11,14)
    }
}
