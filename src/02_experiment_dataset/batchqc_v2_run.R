#!/usr/bin/env Rscript
# batchqc_v2_run.R  —  RUN INSIDE THE R 4.5 CONTAINER (bioc_R45.sif)
#   singularity exec -B /import -B /projects -B /users \
#     --env R_LIBS_USER=/users/biocomp/duran/Rlibs_R45 bioc_R45.sif \
#     Rscript src/02_experiment_dataset/batchqc_v2_run.R
#
# The REAL BatchQC v2.7.3 (Zou et al. PMC12919236) across every pipeline stage.
#   - native EV / lambda / kBET / confounding  -> validate our v1+reimpl battery
#   - v2-NEW AIC goodness-of-fit (nb/lognormal/voom) + DESeq2 DE  -> on count stages
.libPaths(c("/users/biocomp/duran/Rlibs_R45", .libPaths()))
suppressPackageStartupMessages({library(BatchQC);library(edgeR);library(limma);library(jsonlite);library(SummarizedExperiment)})
set.seed(1)
R<-"/projects/mending/Raul/GlomerulusNetwork"; DATA<-file.path(R,"data")
CFGD<-file.path(R,"src/02_experiment_dataset/norm_pipeline"); OUT<-file.path(DATA,"shared","batchqc")
rd<-function(p){m<-as.matrix(read.csv(p,check.names=FALSE,row.names=1));storage.mode(m)<-"double";m}
uq_log<-function(c){c<-c[rowSums(c)>0,,drop=FALSE];uq<-apply(c,2,function(x)quantile(x[x>0],.75,names=FALSE))
  n<-sweep(c,2,uq/exp(mean(log(uq))),"/");log2(n+as.numeric(quantile(n[n>0],.01,names=FALSE)))}
mkse<-function(mat,batch,cond){m<-as.matrix(mat)
  summarized_experiment(m,DataFrame(batch=batch,condition=cond,row.names=colnames(m)))}

stages_of<-function(ds,cfg){
  cc<-fromJSON(file.path(CFGD,cfg),simplifyVector=FALSE)$uq_combat
  samp<-batch<-cond<-character(0)
  for(e in cc$experiments){nm<-e$fname;ct<-unlist(e$ctrl);tr<-unlist(e$treat)
    samp<-c(samp,ct,tr);batch<-c(batch,rep(nm,length(ct)+length(tr)));cond<-c(cond,rep("Control",length(ct)),rep("Treated",length(tr)))}
  dd<-file.path(DATA,paste0(ds,"_data"))
  raw<-rd(file.path(dd,"raw_counts/combined_raw_counts_matrix.csv"))[,samp];raw[is.na(raw)]<-0
  cbs<-rd(file.path(dd,"combatseq_counts/combined_counts_matrix.csv"))[,samp]
  uqc<-rd(file.path(dd,"uq_combat_counts/combined_counts_matrix.csv"))[,samp]
  qn <-rd(file.path(DATA,"shared/batchqc/staged",paste0(ds,"_combatseq_qnorm.csv")))[,samp]
  g<-Reduce(intersect,list(rownames(raw[filterByExpr(raw,group=cond),]),rownames(cbs),rownames(uqc),rownames(qn)))
  L<-function(m)cpm(m[g,],log=TRUE,prior.count=1)
  list(batch=batch,cond=cond,g=g,
    cont=list(  # continuous stage matrices for EV/lambda/kBET
      list(s="raw",X=L(raw)), list(s="ComBat-seq",X=L(cbs)),
      list(s="ComBat-seq+qnorm",X=log2(qn[g,]+1)),
      list(s="UQ+log2",X=uq_log(raw)[g,]), list(s="UQ+log2+ComBat",X=uqc[g,])),
    counts=list(  # integer count stages for AIC-GoF + DESeq2 DE
      list(s="raw",C=round(raw[g,])), list(s="ComBat-seq",C=round(cbs[g,]))))}

kbet_reject<-function(se,assay,batch,k0){
  kb<-tryCatch(run_kBET(se,assay_to_normalize=assay,batch=batch,k0=k0,heuristic=FALSE,n_repeat=25,verbose=FALSE),error=function(e)NULL)
  if(is.null(kb))return(NA)
  v<-tryCatch(kb$summary$kBET.observed[1],error=function(e)NA)
  if(is.na(v)){u<-unlist(kb);hit<-grep("observed",names(u),ignore.case=TRUE);if(length(hit))v<-as.numeric(u[hit[1]])}
  as.numeric(v)}

rows<-list(); gof<-list()
for(cf in list(c("podocyte","experiments_config.json"),c("pec","experiments_config_pec.json"))){
  ds<-cf[1]; D<-stages_of(ds,cf[2]); batch<-D$batch; cond<-D$cond
  se0<-mkse(D$cont[[1]]$X,batch,cond); cm<-confound_metrics(se0,"batch")
  cv<-round(cm[1,grep("Cramer",colnames(cm))],2); pr<-round(cm[1,grep("Pearson",colnames(cm))],2)
  k0<-min(max(3,floor(mean(table(batch)))),length(batch)-1)
  cat(sprintf("\n[%s] confound Pearson=%.2f CramersV=%.2f  k0=%d\n",ds,pr,cv,k0))
  for(st in D$cont){ se<-mkse(st$X,batch,cond)
    ev<-batchqc_explained_variation(se,"batch","condition","features")$EV_table_ind
    rl<-run_lambda(se,"features","batch","condition")
    kbr<-kbet_reject(se,"features",batch,k0)
    rows[[length(rows)+1]]<-data.frame(dataset=ds,stage=st$s,pearson=pr,cramersV=cv,
      ev_batch_mean=round(mean(ev$batch),1),ev_batch_med=round(median(ev$batch),1),
      ev_cond_mean=round(mean(ev$condition),1),lambda_stat=round(rl$lambda_stat,2),
      lambda_correct=grepl("should consider|consider batch",rl$correction_recommendation),
      kBET_reject=round(kbr,3))
    cat(sprintf("  %-18s evB=%.0f lambda=%.2f kBET=%.2f\n",st$s,mean(ev$batch),rl$lambda_stat,kbr))
  }
  for(st in D$counts){ Ci<-st$C; storage.mode(Ci)<-"integer"; se<-mkse(Ci,batch,cond)
    ai<-tryCatch(compute_aic(se,"features","batch","condition"),error=function(e)NULL)
    aicm<-if(!is.null(ai)){a<-ai$AIC_table;nc<-sapply(a,is.numeric);cm2<-colMeans(a[nc],na.rm=TRUE)
      names(which.min(cm2))} else NA
    de<-tryCatch(DE_analyze(se,"DESeq2","batch","condition","features",padj_method="BH"),error=function(e)NULL)
    nde_cond<-nde_batch<-NA
    if(!is.null(de)){padjcol<-function(d)d[[grep("padj|adj",colnames(d),ignore.case=TRUE)[1]]]
      ci<-grep("condition",names(de))[1]; bi<-grep("^batch",names(de))
      nde_cond<-sum(padjcol(de[[ci]])<0.05,na.rm=TRUE)
      nde_batch<-sum(Reduce(`|`,lapply(de[bi],function(d)padjcol(d)<0.05)),na.rm=TRUE)}
    gof[[length(gof)+1]]<-data.frame(dataset=ds,stage=st$s,best_fit_AIC=aicm,
      n_DE_condition=nde_cond,n_DE_batch=nde_batch,pct_genes_batchDE=round(100*nde_batch/nrow(Ci),1))
    cat(sprintf("  [counts %-10s] bestfit=%s  DE_cond=%s DE_batch=%s\n",st$s,aicm,nde_cond,nde_batch))
  }
}
tab<-do.call(rbind,rows); g2<-do.call(rbind,gof)
write.csv(tab,file.path(OUT,"batchqc_v2_battery.csv"),row.names=FALSE)
write.csv(g2,file.path(OUT,"batchqc_v2_gof_de.csv"),row.names=FALSE)
cat("\n===== v2 NATIVE BATTERY =====\n"); print(tab,row.names=FALSE)
cat("\n===== v2 NEW: goodness-of-fit + DESeq2 DE (count stages) =====\n"); print(g2,row.names=FALSE)
cat("\nWritten to",OUT,"\n")
