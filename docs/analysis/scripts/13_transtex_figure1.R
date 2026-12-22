# Usage: Rscript 13_transtex_figure1.R RUNS OUTPUT [Reactome Ensembl-to-all-pathways TSV] 
library(data.table)
source(file.path(dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]))),"figure_theme.R"))
library(ggplot2)

args <- commandArgs(TRUE)
runs <- args[1]
out <- args[2]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
input_dir <- file.path(runs,"results/1_classification/five_class")
read_run <- function(prefix) {
    d <- fread(file.path(input_dir,paste0(prefix,"_five_class.csv")),
               select=c("transcript_id","classification","tissue_set"))
    stopifnot(!anyDuplicated(d$transcript_id))
    d
}
# Align all runs by transcript ID before calculating intersections.
m <- read_run("2_male")
f <- read_run("2_female")
p <- read_run("4_pooled_shared")
stopifnot(setequal(m$transcript_id,f$transcript_id),setequal(m$transcript_id,p$transcript_id))
f <- f[match(m$transcript_id,f$transcript_id)]
p <- p[match(m$transcript_id,p$transcript_id)]
# The male and female sets partition into male only, shared, and female only.
# Pooled confirmation is a subset of the shared set.
summarize <- function(groups,male,female,pooled) {
    rbindlist(lapply(groups,function(g) {
        a <- !is.na(male) & male==g
        b <- !is.na(female) & female==g
        c <- !is.na(pooled) & pooled==g
        d <- data.table(group=g,male_only=sum(a & !b),shared=sum(a & b),
                        female_only=sum(b & !a),pooled_confirmed=sum(a & b & c),
                        male_total=sum(a),female_total=sum(b),union=sum(a | b))
        stopifnot(d$male_only+d$shared==d$male_total,
                  d$female_only+d$shared==d$female_total,
                  d$male_only+d$shared+d$female_only==d$union)
        d
    }))
}
b <- summarize(c("Low","Null","TEn","TSp","Wide"),
               m$classification,f$classification,p$classification)
eligibility <- fread(file.path(runs,"results/1_classification/rin7_sex_runs","1_tissue_eligibility.csv"))
tissue_order <- c("Testis","Liver","Pituitary","Muscle","Brain","Nerve","Spleen","Thyroid",
           "Pancreas","Adrenal Gland","Ovary","Heart","Blood Vessel","Lung","Salivary Gland",
           "Uterus","Prostate","Vagina","Blood","Small Intestine","Bladder","Skin","Stomach",
           "Adipose Tissue","Colon","Breast","Esophagus")
eligible <- eligibility[shared_included==TRUE,SMTS]
tissues <- tissue_order[tissue_order %in% eligible]
stopifnot(setequal(tissues,eligible),length(tissues)==18L)
# For tissue comparisons, only TSp calls enter the sets.
tsp <- function(d) ifelse(d$classification=="TSp",d$tissue_set,NA_character_)
c <- summarize(tissues,tsp(m),tsp(f),tsp(p))
stopifnot(sum(c$male_total)==sum(m$classification=="TSp"),
          sum(c$female_total)==sum(f$classification=="TSp"),
          sum(c$shared)==5310L,sum(c$pooled_confirmed)==4843L)
cols <- c(male_only="Male only",shared="Shared",female_only="Female only")
# Rank by the union of male and female TSp calls. The CSV retains all 18 tissues.
top_tissues <- head(c[order(-union, group)], 10L)
combined_counts <- rbindlist(list(
    b[, .(group,union,male_only,shared,female_only, panel="Expression groups")],
    top_tissues[, .(group,union,male_only,shared,female_only, panel="Top 10 TSp sites")]
))
combined_long <- melt(combined_counts,id.vars=c("panel","group","union"),
    measure.vars=names(cols),variable.name="overlap",value.name="transcripts")
combined_long[, fraction:=ifelse(union>0,transcripts/union,NA_real_)]
combined_long[, overlap:=factor(cols[as.character(overlap)],levels=unname(cols))]
combined_long[, group:=factor(group,levels=rev(c(b$group,top_tissues$group)))]

# Leave counts below 50 and segments narrower than 8.5% unlabeled.
combined_long[, label:=ifelse(transcripts>=50 & fraction>=.11,
    sprintf("%s\n(%.1f%%)",scales::comma(transcripts),100*fraction),"")]
combined_long[, panel:=factor(panel,levels=c("Expression groups","Top 10 TSp sites"))]
combined <- ggplot(combined_long,aes(fraction,group,fill=overlap)) +
    geom_col(width=.82,position=position_stack(reverse=TRUE),color="white",linewidth=.25) +
    geom_text(aes(label=label),position=position_stack(vjust=.5,reverse=TRUE),
        size=TX_LAB,fontface="bold",lineheight=.85,color="#172E40") +
    scale_fill_manual(values=c("Male only"="#ABC9E3","Shared"="#BFDCD5","Female only"="#E7BCDA")) +
    scale_x_continuous(labels=scales::label_percent(),breaks=seq(0,1,.25),
        expand=expansion(mult=c(.005,.005))) +
    facet_grid(panel~.,scales="free_y",space="free_y",switch="y") +
    labs(x="Share of transcripts called in either run",y=NULL,fill=NULL,
         caption="Labels show count and percentage of the row union. Counts below 50 and narrow segments are unlabeled.") +
    tx_theme("classic") +
    theme(axis.line.y=element_blank(),axis.ticks.y=element_blank(),
        panel.spacing=grid::unit(5,"pt"),strip.placement="outside",
        strip.background=element_blank(),strip.text.y.left=element_text(angle=90,face="bold"),
        legend.position="bottom",legend.margin=margin(0,0,0,0),
        plot.caption=element_text(hjust=0,size=TX_SMALL-1),plot.margin=margin(2,6,2,2))
ggsave(file.path(out,"figure1a_class_and_tissue_overlap.pdf"),combined,width=7.2,height=5,device=grDevices::pdf)
ggsave(file.path(out,"figure1a_class_and_tissue_overlap.png"),combined,width=7.2,height=5,dpi=TX_DPI,bg="white")

# Figure 1B and Table 3. A gene enters an anchor class when the same
# transcript has that class in both sex runs. Only discordant siblings enter
# the destination counts, once per transcript, anchor class and sex.
sibling_out <- out
dir.create(sibling_out,recursive=TRUE,showWarnings=FALSE)
class_order <- c("Low","Null","TEn","TSp","Wide")
families <- fread(file.path(input_dir,"2_male_five_class.csv"),
                  select=c("transcript_id","gene_id"))
stopifnot(identical(families$transcript_id,m$transcript_id))
calls <- families[,.(transcript_id,gene_id,male=m$classification,female=f$classification)]
anchors <- unique(calls[male==female,.(gene_id,anchor=male)])
changed <- calls[male!=female]
evidence <- merge(anchors,changed,by="gene_id",allow.cartesian=TRUE)
stopifnot(!anyDuplicated(evidence[,.(anchor,transcript_id)]))
long <- melt(evidence,id.vars=c("gene_id","anchor","transcript_id"),
             measure.vars=c("male","female"),variable.name="sex",value.name="destination")
counts <- long[,.(transcripts=.N,genes=uniqueN(gene_id)),by=.(anchor,destination,sex)]
counts <- merge(CJ(anchor=class_order,destination=class_order,sex=c("male","female")),
                counts,all.x=TRUE,by=c("anchor","destination","sex"))
counts[is.na(transcripts),`:=`(transcripts=0L,genes=0L)]
counts[, fraction:=transcripts/sum(transcripts),by=.(anchor,sex)]
stopifnot(sum(counts$transcripts)==2L*nrow(evidence))
fwrite(counts,file.path(sibling_out,"figure1b_sibling_class_counts.csv"))
counts[, anchor:=factor(anchor,levels=rev(class_order))]
counts[, destination:=factor(destination,levels=class_order)]
counts[, sex:=factor(sex,levels=c("male","female"),labels=c("Male","Female"))]
counts[, label:=ifelse(transcripts>=50 & fraction>=.16,
    sprintf("%s (%.1f%%)",scales::comma(transcripts),100*fraction),"")]
plot <- ggplot(counts,aes(fraction,anchor,fill=destination))+
    geom_col(width=.78,position=position_stack(reverse=TRUE),color="white",linewidth=.25)+
    geom_text(aes(label=label),position=position_stack(vjust=.5,reverse=TRUE),
              size=TX_LAB,fontface="bold",color="#193345")+
    scale_fill_manual(values=c(Low="#ABC9E3",Null="#DDE2EB",TEn="#F2D49F",TSp="#E7BCDA",Wide="#BFDCD5"))+
    scale_x_continuous(labels=scales::label_percent(),breaks=seq(0,1,.25),expand=expansion(mult=c(.005,.005)))+
    facet_grid(~sex)+tx_theme("classic")+
    labs(title="Expression classes of discordant sibling isoforms",
         x="Share of discordant siblings",y="Shared anchor class",fill=NULL,
         caption="Anchor genes share a same-class transcript across sexes. Each bar shows the destination classes of their discordant siblings.")+
    theme(legend.position="bottom",strip.background=element_blank(),panel.spacing=grid::unit(20,"pt"),
          plot.title=element_text(face="bold"),plot.caption=element_text(size=TX_SMALL-1,hjust=0))
ggsave(file.path(sibling_out,"figure1b_sibling_class_changes.pdf"),plot,width=8.6,height=3.65,device=grDevices::pdf)
ggsave(file.path(sibling_out,"figure1b_sibling_class_changes.png"),plot,width=8.6,height=3.65,dpi=TX_DPI,bg="white")


# Figure 1C. Match the groups and tissue rows displayed in Figure 1A.
tex <- readRDS(file.path(runs,"TransTEx_GTEx_v11_transcripts_flat.rds"))
biotype <- tex$transcript_biotype[match(m$transcript_id,tex$transcript_id)]
stopifnot(!anyNA(biotype))
make_biotypes <- function(groups, male, female, section) {
    rbindlist(lapply(groups,function(g) {
        a <- !is.na(male) & male==g
        b <- !is.na(female) & female==g
        keep <- a|b
        data.table(group=g,section=section,biotype=biotype[keep],
                   overlap=ifelse(a[keep]&b[keep],"Shared",ifelse(a[keep],"Male only","Female only")))
    }))
}
bio <- rbindlist(list(make_biotypes(b$group,m$classification,f$classification,"Expression groups"),
                     make_biotypes(top_tissues$group,tsp(m),tsp(f),"Top 10 TSp sites")))
raw <- bio[,.(transcripts=.N),by=.(section,group,overlap,biotype)]
fwrite(raw,file.path(out,"figure1c_biotype_counts.csv"))
top_bio <- head(raw[,.(n=sum(transcripts)),by=biotype][order(-n,biotype)]$biotype,6)
bio_plot <- raw[,.(transcripts=sum(transcripts)),by=.(section,group,overlap,
                    biotype=ifelse(biotype %in% top_bio,biotype,"Other"))]
bio_plot[, share:=transcripts/sum(transcripts),by=.(section,group,overlap)]
bio_plot[, group:=factor(group,levels=c(b$group,top_tissues$group))]
bio_plot[, overlap:=factor(overlap,levels=c("Male only","Shared","Female only"))]
bio_plot[, biotype:=factor(biotype,levels=c(top_bio,"Other"))]
bio_fig <- ggplot(bio_plot,aes(group,share,fill=biotype)) +
    geom_col(width=.83,color="white",linewidth=.13) +
    geom_text(aes(label=ifelse(share>=.16,scales::percent(share,accuracy=1),"")),
        position=position_stack(vjust=.5),size=TX_LAB,fontface="bold",color="#193345") +
    facet_grid(overlap~section,scales="free_x",space="free_x") +
    scale_fill_manual(values=c("#86B6AD","#C8A2C8","#F2CA88","#A9C6E0","#DA9E9A","#BFCDA5","#DFE3EB"),
        labels=function(x) gsub("_"," ",x)) +
    scale_y_continuous(labels=scales::label_percent(),expand=expansion(mult=c(0,.03))) +
    labs(title="Transcript biotypes across expression classes and TSp tissues",
         x=NULL,y="Share of transcripts",fill=NULL) +
    tx_theme("minimal") +
    theme(axis.text.x=element_text(angle=38,hjust=1),legend.position="right",
          legend.text=element_text(size=TX_SMALL),
          panel.grid.major.x=element_blank(),plot.title=element_text(face="bold"))
ggsave(file.path(out,"figure1c_transcript_biotypes.pdf"),bio_fig,width=9.5,height=5,device=grDevices::pdf)
ggsave(file.path(out,"figure1c_transcript_biotypes.png"),bio_fig,width=9.5,height=5,dpi=TX_DPI,bg="white")

# Supplementary Figure S1 compares the five destination classes among the discordant
# siblings in 1B. Count each gene once per class, pooling both sex runs.
# Figure 1F uses a separate background for each tissue.
stable_id <- function(x) sub("\\..*$","",x)
sex_levels <- c("Male only","Female only")
sex_colors <- c("Male only"="#729CBD","Female only"="#CC91BC")
save_panel <- function(plot, name, width, height) {
    ggsave(file.path(out,paste0(name,".pdf")),plot,width=width,height=height,device=grDevices::pdf)
    ggsave(file.path(out,paste0(name,".png")),plot,width=width,height=height,dpi=TX_DPI,bg="white")
}

# A site is unique when only one run calls that transcript TSp in that tissue.
# A transcript called TSp in different tissues contributes at each of its sites.
tsp_m <- tsp(m)
tsp_f <- tsp(f)
sites <- rbindlist(lapply(tissues,function(site) {
    a <- which(tsp_m == site)
    b <- which(tsp_f == site)
    i <- union(a,b)
    families[i,.(transcript_id,gene_id,tissue=site,group=ifelse(i %in% intersect(a,b),
        "Shared",ifelse(i %in% a,"Male only","Female only")))]
}))
unique_sites <- sites[group!="Shared"]
fwrite(unique_sites,file.path(out,"figure1e_unique_tsp_transcripts.csv"))
site_counts <- unique_sites[,.(transcripts=.N,genes=uniqueN(stable_id(gene_id))),by=.(tissue,group)]
site_counts <- merge(CJ(tissue=tissues,group=sex_levels),site_counts,all.x=TRUE)
site_counts[is.na(transcripts),`:=`(transcripts=0L,genes=0L)]
site_counts[, total_tsp:=sites[.BY$tissue==tissue & group %in% c(.BY$group,"Shared"),.N],
            by=.(tissue,group)]
site_counts[,fraction:=transcripts/total_tsp]
stopifnot(sum(site_counts$transcripts)==sum(c$male_only+c$female_only))
fwrite(site_counts,file.path(out,"figure1e_unique_tsp_site_counts.csv"))
site_order <- site_counts[,.(total=sum(transcripts)),by=tissue][order(total,tissue)]$tissue
site_counts[,tissue:=factor(tissue,levels=site_order)]
site_counts[,group:=factor(group,levels=sex_levels)]
site_counts[,label:=sprintf("%s (%s)",scales::comma(transcripts),
    ifelse(is.na(fraction),"NA",scales::percent(fraction,accuracy=.1)))]
fig_e <- ggplot(site_counts,aes(tissue,transcripts,fill=group))+
    geom_col(width=.74,colour="white",linewidth=.2)+
    geom_text(aes(label=ifelse(transcripts>=60,scales::comma(transcripts),"")),
        position=position_stack(vjust=.5),size=TX_LAB,fontface="bold",colour="#192D3E")+
    scale_fill_manual(values=sex_colors)+
    scale_x_discrete(limits=rev(site_order),labels=function(x) stringr::str_wrap(x,12))+
    scale_y_continuous(expand=expansion(mult=c(0,.17)))+
    labs(title="Unique tissue-specific transcript calls by sex",
         x=NULL,y="Unique TSp transcripts",fill=NULL)+
    tx_theme("minimal")+theme(panel.grid.major.x=element_blank(),legend.position="right",
        plot.title=element_text(face="bold"),axis.text.x=element_text(size=TX_SMALL,angle=38,hjust=1))
save_panel(fig_e,"figure1d_unique_tsp_sites",9.5,3.3)

reactome_file <- args[3L]
if (!is.na(reactome_file)) {
    map <- fread(cmd=paste("LC_ALL=C awk -F '\\t' '$1 ~ /^ENSG/ && $6 == \"Homo sapiens\"'",shQuote(reactome_file)),
                 header=FALSE,select=c(1,2,4),col.names=c("gene","pathway","name"))
    map <- unique(map)
    # Gene-level one-sided over-representation. Keep all tested rows, including zero hits.
    enrichment <- function(background, groups) {
        background <- unique(background)
        universe <- unique(map[gene %chin% background,gene])
        membership <- map[gene %chin% universe]
        if (!length(universe)) return(data.table())
        rbindlist(lapply(names(groups),function(label) {
            input <- intersect(universe,groups[[label]])
            d <- membership[,.(hits=sum(gene %chin% input),background_hits=.N,
                hit_genes=paste(sort(gene[gene %chin% input]),collapse=";")),by=.(pathway,name)]
            d <- d[background_hits>=5]
            d[, `:=`(group=label,n=length(input),background_n=length(universe))]
            d[, `:=`(share=hits/n,expected=n*background_hits/background_n,
                p=phyper(hits-1,background_hits,background_n-background_hits,n,lower.tail=FALSE))]
            d[,fold:=hits/expected]
            d
        }))
    }
    gene_classes <- unique(melt(evidence[,.(gene=stable_id(gene_id),male,female)],
        id.vars="gene",value.name="destination")[,.(gene,destination)])
    d <- enrichment(gene_classes$gene,setNames(lapply(class_order,function(g)
        gene_classes[destination==g,gene]),class_order))
    d[,FDR:=p.adjust(p,"BH")]
    fwrite(d,file.path(out,"figureS1_discordant_class_pathways.csv"))

    # Limit display to pathways with at least three hits in one group. Rank by FDR first,
    # then nominal P. Cell colour reflects observed/expected gene overlap.
    pathway_plot <- function(data, keys, title, by_class=FALSE) {
        shown <- unique(data[hits>=3 & fold>1][order(FDR,p,-hits,pathway),pathway])
        if (by_class) {
            # Represent the leading pathways from each class in the comparison.
            per_class <- data[hits>=3 & fold>1][order(FDR,p,-hits,pathway),
                head(pathway,2L),by=group]$V1
            shown <- shown[shown %chin% head(unique(c(per_class,shown)),keys)]
        } else {
            shown <- head(shown,keys)
        }
        x <- copy(data[pathway %in% shown])
        pathway_labels <- x[,.(label=if (uniqueN(pathway)>1L) NA_character_ else name[1L]),by=name]
        x[,label:=ifelse(name %chin% pathway_labels[is.na(label),name],paste(name,pathway),name)]
        lookup <- unique(x[,.(pathway,label)])
        x[,label:=factor(label,levels=rev(lookup$label[match(shown,lookup$pathway)]))]
        x[,cell:=ifelse(n>0,sprintf("%d (%.1f%%)%s",hits,100*share,ifelse(FDR<=.05," *","")),"NA")]
        ggplot(x,aes(group,label,fill=log2(pmax(fold,.25))))+
            geom_tile(color="white",linewidth=.65)+geom_text(aes(label=cell),size=TX_LAB,fontface="bold")+
            scale_y_discrete(labels=function(x) stringr::str_wrap(x,34))+
            scale_fill_gradient2(low="#CADDED",mid="#F4F4F4",high="#E39C76",
                limits=c(-2,2),oob=scales::squish,breaks=c(-2,-1,0,1,2),
                labels=c("<=0.25","0.5","1","2",">=4"),na.value="#F0F0F0")+
            labs(title=title,x=NULL,y=NULL,fill="Observed / expected",
                caption="Labels show genes (% of annotated group). * BH FDR <= 0.05. Blank cells fall below the tissue background cutoff of five genes.")+
            tx_theme("minimal")+theme(panel.grid=element_blank(),legend.position="bottom",
                plot.title=element_text(face="bold"),plot.caption=element_text(hjust=0),
                panel.spacing.x=grid::unit(10,"pt"))
    }
    d[,group:=factor(group,levels=class_order)]
    save_panel(pathway_plot(d,12,"Reactome pathways across discordant sibling classes",
        by_class=TRUE),
        "figureS1_discordant_class_pathways",9,6.2)

    # Each tissue background includes genes called TSp by either sex in that
    # tissue. A gene may appear in both unique sets via distinct isoforms.
    results <- rbindlist(lapply(tissues,function(site) {
        s <- sites[tissue==site]
        d <- enrichment(stable_id(s$gene_id),setNames(lapply(sex_levels,function(g)
            stable_id(s[group==g,gene_id])),sex_levels))
        if (nrow(d)) d[,tissue:=site]
        d
    }),fill=TRUE)
    results[,FDR:=p.adjust(p,"BH")]
    fwrite(results,file.path(out,"figure1f_unique_tsp_pathways.csv"))
    # Display the two largest unique-site lists per sex. CSV covers all tissues.
    focus <- unique(site_counts[order(-transcripts,tissue),head(tissue,2L),by=group]$V1)
    results[,group:=factor(group,levels=sex_levels)]
    results[,tissue:=factor(tissue,levels=rev(site_order))]
    fig_f <- pathway_plot(results[tissue %in% focus],10,
        "Reactome pathways in sex-unique TSp calls")+
        facet_grid(~tissue)+theme(axis.text.x=element_text(size=TX_SMALL,angle=38,hjust=1))
    save_panel(fig_f,"figure1e_unique_tsp_pathways",10,6)
}

# Compile a vector plate from the plot objects. Figure S1 stays separate.
locus_file <- file.path(runs,"results/3_fig2_network_tf","figure1g_locus_targeting.csv")
if (exists("fig_f") && file.exists(locus_file)) {
    library(patchwork)
    q <- fread(locus_file)[is.finite(delta)]
    q[,panel:=factor(tissue,levels=c("Thyroid","Spleen"),
        labels=c("Thyroid | Male-unique","Spleen | Female-unique"))]
    q[,category:=factor(category,levels=c("Stable TSp control","Sex-unique TSp"))]
    g <- ggplot(q,aes(delta,category,colour=category))+
        geom_vline(xintercept=0,linetype=2,colour="#A1ACB8")+
        geom_point(position=position_jitter(height=.08,width=0,seed=91),size=2.6,alpha=.8)+
        stat_summary(fun=median,geom="point",shape=18,size=4.5,colour="#202631")+
        facet_grid(~panel)+scale_colour_manual(values=c("#8291A4","#327B87"),guide="none")+
        labs(title="Sibling-promoter targeting",x="LIONESS contrast toward the labeled sex",y=NULL)+
        tx_theme("minimal")+theme(plot.title=element_text(face="bold"))
    compact <- function(x,tag,title) x+labs(tag=tag,title=title,caption=NULL)+
        theme(plot.title=element_text(size=TX_BASE+1,face="bold"),plot.tag=element_text(size=TX_BASE+4,face="bold"),
              plot.margin=margin(2,4,2,2),legend.box.spacing=grid::unit(1,"pt"))
    # The compact plate uses count-only labels for panels A and B.
    a_plate <- combined %+% copy(combined_long)[,label:=ifelse(
        transcripts>=50 & fraction>=.16,scales::comma(transcripts),"")]
    b_plate <- plot %+% copy(counts)[,label:=ifelse(
        transcripts>=50 & fraction>=.20,scales::comma(transcripts),"")]
    f_data <- copy(fig_f$data)
    f_data[,cell:=ifelse(hits>0,as.character(hits),"")]
    f_plate <- (fig_f %+% f_data)+labs(subtitle=NULL)+
        scale_x_discrete(labels=c("Male only"="Male","Female only"="Female"))+
        scale_y_discrete(labels=function(x) stringr::str_trunc(x,33))+
        theme(axis.text.y=element_text(size=TX_SMALL-1),axis.text.x=element_text(angle=0))
    row <- function(...) wrap_elements(full=wrap_plots(...))
    plate <- wrap_plots(
        row(compact(a_plate,"A","Shared and unique calls"),compact(b_plate,"B","Discordant sibling isoforms")),
        row(compact(bio_fig,"C","Transcript biotypes")),
        row(compact(fig_e,"D","Unique TSp calls by tissue")),
        row(compact(f_plate,"E","Pathways in sex-unique TSp calls"),compact(g,"F","Sibling-promoter targeting")),
        ncol=1,heights=c(1.08,1.14,.74,1.03))
    save_panel(plate,"figure1_compiled",11,13.5)
}
