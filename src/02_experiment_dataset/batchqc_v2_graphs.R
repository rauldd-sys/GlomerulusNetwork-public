#!/usr/bin/env Rscript
# batchqc_v2_graphs.R  —  RUN INSIDE bioc_R45.sif
# Generates the v2 visual suite (PCA, UMAP, EV, volcano, p-value hist, AIC boxplot,
# dendrogram) AND a fine-grained "how significant is batch DE" breakdown.
.libPaths(c("/users/biocomp/duran/Rlibs_R45", .libPaths()))
suppressPackageStartupMessages({library(BatchQC);library(edgeR);library(jsonlite)
  library(SummarizedExperiment);library(ggplot2)})
set.seed(1)
R<-"/projects/mending/Raul/GlomerulusNetwork"; DATA<-file.path(R,"data")
CFGD<-file.path(R,"src/02_experiment_dataset/norm_pipeline")
PL<-file.path(DATA,"shared","batchqc","v2_plots"); dir.create(PL,showWarnings=FALSE,recursive=TRUE)
rd<-function(p){m<-as.matrix(read.csv(p,check.names=FALSE,row.names=1));storage.mode(m)<-"double";m}
sv<-function(obj,f,w=7,h=5){tryCatch({ggsave(file.path(PL,f),obj,width=w,height=h,dpi=130);cat("  saved",f,"\n")},
  error=function(e)cat("  [skip]",f,":",conditionMessage(e),"\n"))}
padjcol<-function(d)d[[grep("padj|adj|FDR",colnames(d),ignore.case=TRUE)[1]]]
lfccol <-function(d)d[[grep("log2|logFC|FoldChange|Coef",colnames(d),ignore.case=TRUE)[1]]]

det<-list()
for(cf in list(c("podocyte","experiments_config.json"),c("pec","experiments_config_pec.json"))){
  ds<-cf[1]; cc<-fromJSON(file.path(CFGD,cf[2]),simplifyVector=FALSE)$uq_combat
  samp<-batch<-cond<-character(0)
  for(e in cc$experiments){nm<-e$fname;ct<-unlist(e$ctrl);tr<-unlist(e$treat)
    samp<-c(samp,ct,tr);batch<-c(batch,rep(nm,length(ct)+length(tr)));cond<-c(cond,rep("Control",length(ct)),rep("Treated",length(tr)))}
  dd<-file.path(DATA,paste0(ds,"_data"))
  raw<-rd(file.path(dd,"raw_counts/combined_raw_counts_matrix.csv"))[,samp];raw[is.na(raw)]<-0
  uqc<-rd(file.path(dd,"uq_combat_counts/combined_counts_matrix.csv"))[,samp]
  g<-Reduce(intersect,list(rownames(raw[filterByExpr(raw,group=cond),]),rownames(uqc)))
  Ci<-round(raw[g,]);storage.mode(Ci)<-"integer"
  cd<-DataFrame(batch=batch,condition=cond,row.names=samp)
  se<-summarized_experiment(Ci,cd)
  se<-normalize_SE(se,"CPM",TRUE,"features","logCPM","condition","batch")
  assay(se,"uqcombat")<-as.matrix(uqc[g,])
  cat(sprintf("\n[%s] generating plots\n",ds))
  # ---- DESeq2 DE + significance breakdown ----
  de<-tryCatch(DE_analyze(se,"DESeq2","batch","condition","features",padj_method="BH"),error=function(e)NULL)
  if(!is.null(de)){
    ci<-grep("condition",names(de))[1]; bi<-grep("^batch",names(de))
    f<-function(d){p<-padjcol(d);l<-abs(lfccol(d))
      c(p05=mean(p<0.05,na.rm=TRUE),p01=mean(p<0.01,na.rm=TRUE),p1e5=mean(p<1e-5,na.rm=TRUE),
        p1e10=mean(p<1e-10,na.rm=TRUE),med_absL2FC_sig=median(l[p<0.05],na.rm=TRUE),
        pct_bigFC=mean(l>1 & p<0.05,na.rm=TRUE))}
    # batch: union for binary, but show per-first-contrast distribution detail
    bc<-de[[bi[1]]]; cc1<-de[[ci]]
    det[[length(det)+1]]<-data.frame(dataset=ds,contrast="batch (1 pairwise)",t(round(100*f(bc)[1:4],1)),
      med_absL2FC_sig=round(f(bc)[5],2),pct_bigFC_gt1=round(100*f(bc)[6],1))
    det[[length(det)+1]]<-data.frame(dataset=ds,contrast="condition",t(round(100*f(cc1)[1:4],1)),
      med_absL2FC_sig=round(f(cc1)[5],2),pct_bigFC_gt1=round(100*f(cc1)[6],1))
    sv(tryCatch(volcano_plot(bc,0.05,1),error=function(e)NULL),sprintf("%s_volcano_batch.png",ds))
    sv(tryCatch(volcano_plot(cc1,0.05,1),error=function(e)NULL),sprintf("%s_volcano_condition.png",ds))
    sv(tryCatch(pval_plotter(bc),error=function(e)NULL),sprintf("%s_pval_hist_batch.png",ds))
  }
  # ---- PCA (batch & condition), UMAP, EV, AIC, dendrogram ----
  sv(tryCatch(PCA_plotter(se,500,"batch","condition","batch","logCPM",1,2,FALSE),error=function(e)NULL),sprintf("%s_PCA_raw.png",ds))
  sv(tryCatch(PCA_plotter(se,500,"batch","condition","batch","uqcombat",1,2,FALSE),error=function(e)NULL),sprintf("%s_PCA_uqcombat.png",ds))
  nb<-min(5,length(samp)-1)
  sv(tryCatch(umap(se,"logCPM","batch","condition",neighbors=nb,min_distance=0.1,spread=1,exploratory=FALSE,log_option=FALSE),error=function(e)NULL),sprintf("%s_UMAP_raw.png",ds))
  sv(tryCatch(umap(se,"uqcombat","batch","condition",neighbors=nb,min_distance=0.1,spread=1,exploratory=FALSE,log_option=FALSE),error=function(e)NULL),sprintf("%s_UMAP_uqcombat.png",ds))
  # EV on edgeR logCPM (same assay as batchqc_v2_run.R -> matches the report table).
  # v2's EV_plotter dumps raw column names as 8 overlapping x-labels, so build a clean boxplot.
  assay(se,"evcpm")<-edgeR::cpm(assay(se,"features"),log=TRUE,prior.count=1)
  ev<-tryCatch(batchqc_explained_variation(se,"batch","condition","evcpm"),error=function(e)NULL)
  if(!is.null(ev)){
    t<-ev$EV_table_ind
    long<-data.frame(Source=factor(rep(c("Batch","Condition","Unexplained"),each=nrow(t)),
                                   levels=c("Batch","Condition","Unexplained")),
                     Pct=c(t$batch,t$condition,t$Unexplained))
    p<-ggplot(long,aes(Source,Pct,fill=Source))+geom_boxplot(outlier.size=0.4,linewidth=0.3)+
       labs(title=sprintf("Variance explained by source — %s (raw)",ds),
            x=NULL,y="% variance explained")+ylim(0,100)+
       theme_bw(base_size=13)+theme(legend.position="none")
    sv(p,sprintf("%s_EV_raw.png",ds),w=7.5,h=5)
  }
  ai<-tryCatch(compute_aic(se,"features","batch","condition"),error=function(e)NULL)
  if(!is.null(ai)) sv(ai$AIC_boxplot,sprintf("%s_AIC_goodnessoffit.png",ds))
  sv(tryCatch(dendrogram_plotter(se,"logCPM","batch","condition")$plot,error=function(e)NULL),sprintf("%s_dendrogram_raw.png",ds))
}
br<-do.call(rbind,det)
write.csv(br,file.path(DATA,"shared/batchqc","batchqc_v2_DE_significance_detail.csv"),row.names=FALSE)
cat("\n===== HOW SIGNIFICANT IS BATCH DE (vs condition) — % genes below FDR threshold =====\n")
print(br,row.names=FALSE)
cat("\nplots ->",PL,"\n")
