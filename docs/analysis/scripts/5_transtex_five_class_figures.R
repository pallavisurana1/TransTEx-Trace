# Usage: Rscript 5_transtex_five_class_figures.R [prior results] [new results]
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
})
source(file.path(dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]))),"figure_theme.R"))
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)))
runs_dir <- dirname(dirname(script))
args <- commandArgs(TRUE)
prior <- if (length(args)) args[1L] else file.path(runs_dir,"results/1_classification/rin7_sex_runs")
out <- if (length(args)>1L) args[2L] else file.path(runs_dir,"results/1_classification/five_class")
classes <- c("TSp","TEn","Wide","Low","Null")
cohorts <- c("Overall (27)","Pooled shared (18)","Female (18)","Male (18)")
prefixes <- c("1_pooled","4_pooled_shared","2_female","2_male")
failure_reasons <- c("failed_FC_MAX","failed_EMP_p")

read_calls <- function(i) {
    parent <- if (i==2L) out else prior
    name <- paste0(prefixes[i],"_transtex.csv")
    d <- fread(file.path(parent,name))
    # The previous run stored these same gate decisions as Unconfirmed.
    stopifnot(all(d[classification=="Unconfirmed",status] %in% failure_reasons))
    d[status %in% failure_reasons,classification:="Low"]
    stopifnot(all(d$classification %in% classes), !anyDuplicated(d$transcript_id),
              !anyNA(d$status), nrow(d)==385659L,
              all(d[classification=="Null",tissues_above_right_ip]==0L),
              all(d[classification=="Low" & tissues_above_right_ip>0,status] %in% failure_reasons),
              all(d[classification %in% c("TSp","TEn"),log2_fc_max>=1 & empirical_p<=0.05]))
    fwrite(d,file.path(out,paste0(prefixes[i],"_five_class.csv")))
    d
}
calls <- lapply(seq_along(cohorts),read_calls)
reference <- calls[[1L]]$transcript_id
stopifnot(all(vapply(calls,function(d) identical(reference,d$transcript_id),logical(1L))))
n <- length(reference)
counts <- rbindlist(lapply(seq_along(calls),function(i) {
    d <- calls[[i]]
    data.table(cohort=cohorts[i],classification=classes,
               transcripts=as.integer(table(factor(d$classification,levels=classes))))
}))
counts[,proportion:=transcripts/n]
stopifnot(all(counts[,sum(transcripts),by=cohort]$V1==n))
fwrite(counts,file.path(out,"5_class_counts.csv"))
reasons <- rbindlist(lapply(seq_along(calls),function(i)
    calls[[i]][classification=="Low",.(cohort=cohorts[i],transcripts=.N),by=status]))
fwrite(reasons,file.path(out,"5_low_class_reasons.csv"))

paired <- list(c(3L,4L),c(2L,3L),c(2L,4L),c(1L,2L))
pair_names <- c("Female to male","Pooled shared to female",
                "Pooled shared to male","Overall to pooled shared")
transitions <- rbindlist(lapply(seq_along(paired),function(i) {
    pair <- paired[[i]]
    from <- factor(calls[[pair[1L]]]$classification,levels=classes)
    to <- factor(calls[[pair[2L]]]$classification,levels=classes)
    d <- as.data.table(table(from,to))
    setnames(d,"N","transcripts")
    d[,comparison:=pair_names[i]]
    d[,row_proportion:=transcripts/sum(transcripts),by=from]
    d
}))
stopifnot(all(transitions[,sum(transcripts),by=comparison]$V1==n))
fwrite(transitions,file.path(out,"5_class_transitions.csv"))
agreement <- transitions[,.(same_class=sum(transcripts[from==to]),total=sum(transcripts)),by=comparison]
agreement[,proportion:=same_class/total]
fwrite(agreement,file.path(out,"5_class_agreement.csv"))

palette <- c(TSp="#874C79",TEn="#B85529",Wide="#007582",Low="#587392",Null="#D8DEE5")
counts[,classification:=factor(classification,levels=classes)]
counts[,cohort:=factor(cohort,levels=rev(cohorts))]
p1 <- ggplot(counts,aes(proportion,cohort,fill=classification)) +
    geom_col(width=.66,position=position_stack(reverse=TRUE),colour="white",linewidth=.22) +
    scale_fill_manual(values=palette) +
    scale_x_continuous(labels=scales::label_percent(),breaks=seq(0,1,.2),expand=expansion(mult=c(0,.035))) +
    labs(title="Transcript expression classes across GTEx v11 cohorts",
         subtitle="Tissue groups in parentheses. Each bar contains 385,659 transcripts.",
         x="Share of transcripts",y=NULL,fill=NULL) +
    tx_theme("minimal") +
    theme(legend.position="bottom",panel.grid.major.y=element_blank(),
          panel.grid.minor=element_blank(),plot.title=element_text(face="bold"))
transitions[,comparison:=factor(comparison,levels=pair_names)]
transitions[,from:=factor(from,levels=rev(classes))]
transitions[,to:=factor(to,levels=classes)]
p2 <- ggplot(transitions,aes(to,from,fill=row_proportion)) +
    geom_tile(colour="white",linewidth=.5) +
    geom_text(aes(label=scales::comma(transcripts),colour=row_proportion>.52),size=TX_LAB,fontface="bold") +
    scale_colour_manual(values=c("FALSE"="#132336","TRUE"="white"),guide="none") +
    scale_fill_gradient(low="#EFF4F8",high="#194F78",limits=c(0,1),
                        labels=scales::label_percent(),name="Share of source class") +
    facet_wrap(~comparison,ncol=2) + coord_equal() +
    labs(title="Transcript class transitions across cohorts",
         subtitle="Cell labels give counts. Color shows the percentage of each source row.",
         x="Destination class",y="Source class") +
    tx_theme("minimal") +
    theme(legend.position="bottom",panel.grid=element_blank(),
          plot.title=element_text(face="bold"),strip.text=element_text(face="bold"),
          panel.spacing=unit(1.2,"lines"))
save_figure <- function(name,p,width,height) {
    ggsave(file.path(out,paste0(name,".pdf")),p,device=grDevices::pdf,width=width,height=height,bg="white")
    ggsave(file.path(out,paste0(name,".png")),p,width=width,height=height,dpi=300,bg="white")
}
reason_labels <- c(below_all_right_IP="Below all right cutoffs",
                   failed_FC_MAX="Failed FC-MAX",failed_EMP_p="Failed empirical P")
reasons[,reason:=factor(reason_labels[status],levels=unname(reason_labels))]
reasons[,cohort:=factor(cohort,levels=rev(cohorts))]
reasons[,fraction:=transcripts/sum(transcripts),by=cohort]
p3 <- ggplot(reasons,aes(fraction,cohort,fill=reason)) +
    geom_col(width=.66,position=position_stack(reverse=TRUE),colour="white",linewidth=.22) +
    scale_fill_manual(values=c("Below all right cutoffs"="#587392","Failed FC-MAX"="#A96D24",
                               "Failed empirical P"="#874C79")) +
    scale_x_continuous(labels=scales::label_percent(),expand=expansion(mult=c(0,.035))) +
    labs(title="Why transcripts were classified as Low",
         subtitle="Only transcripts assigned to the Low class are included.",
         x="Share of Low transcripts",y=NULL,fill=NULL) +
    tx_theme("minimal") +
    theme(legend.position="bottom",panel.grid.major.y=element_blank(),
          panel.grid.minor=element_blank(),plot.title=element_text(face="bold"))
save_figure("5_low_class_reasons",p3,8,4.2)
save_figure("5_class_composition",p1,8,4.2)
save_figure("5_class_transitions",p2,8.5,8.1)
print(counts)
print(agreement)
