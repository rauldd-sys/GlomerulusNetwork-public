#!/usr/bin/env Rscript
# batchqc_full_battery.R
#
# COMPLETE BatchQC test battery across all normalization stages (pod & PEC).
#
# Installed package is BatchQC v1.17.3 (v2 from Zou et al. PMC12919236 needs
# R>=4.5, unavailable here). So this script:
#   (A) runs the FULL v1.17.3 package suite and extracts every diagnostic as a
#       number (not just explained_variation), and
#   (B) implements the v2-NEW quantitative metrics directly from the paper:
#       Cramer's V confounding, Lambda (signal-to-noise) statistic, kBET
#       rejection rate, and a batch:residual variation ratio.
#
# Stage matrices are the faithful pipeline representations on a common gene set.

.libPaths(c("/users/biocomp/duran/Rlibs", .libPaths()))
suppressPackageStartupMessages({
  library(BatchQC); library(edgeR); library(limma); library(jsonlite)
})
set.seed(1)
ROOT <- "/projects/mending/Raul/GlomerulusNetwork"; DATA <- file.path(ROOT,"data")
CFGD <- file.path(ROOT,"src/02_experiment_dataset/norm_pipeline")
OUT  <- file.path(DATA,"shared","batchqc"); dir.create(OUT,showWarnings=FALSE,recursive=TRUE)
rd <- function(p){m<-as.matrix(read.csv(p,check.names=FALSE,row.names=1));storage.mode(m)<-"double";m}
uq_log <- function(c){c<-c[rowSums(c)>0,,drop=FALSE]; uq<-apply(c,2,function(x)quantile(x[x>0],.75,names=FALSE))
  n<-sweep(c,2,uq/exp(mean(log(uq))),"/"); log2(n+as.numeric(quantile(n[n>0],.01,names=FALSE)))}

# ---------- v2 metrics implemented from PMC12919236 ----------
cramerV <- function(b,cc){t<-table(b,cc); chi<-suppressWarnings(chisq.test(t)$statistic)
  as.numeric(sqrt((chi/sum(t))/(min(dim(t))-1)))}
lambda_stat <- function(X,batch,cond){            # lambda=(SSB/(SSB+SSG))*(SSG/SSE) per gene
  Dc<-model.matrix(~factor(cond)); Df<-model.matrix(~factor(cond)+factor(batch))
  Y<-t(X); sst<-colSums(scale(Y,scale=FALSE)^2)
  ssr<-function(D)colSums((Y-D%*%qr.solve(crossprod(D),t(D))%*%Y)^2)
  sse<-ssr(Df); ssg<-sst-ssr(Dc); ssb<-ssr(Dc)-sse
  ssb<-pmax(ssb,1e-12); ssg<-pmax(ssg,1e-12); sse<-pmax(sse,1e-12)
  median(log((ssb/(ssb+ssg))*(ssg/sse)))}
kbet_rate <- function(X,batch,alpha=0.05){        # chi^2 neighbourhood-mixing rejection rate
  emb<-prcomp(t(X))$x[,1:min(10,ncol(X)),drop=FALSE]; n<-nrow(emb)
  bf<-table(batch)/n; bl<-names(bf); k0<-min(max(3,floor(mean(table(batch)))),n-1)
  Dm<-as.matrix(dist(emb))
  rej<-sapply(1:n,function(i){nb<-order(Dm[i,])[1:(k0+1)]
    obs<-as.numeric(table(factor(batch[nb],levels=bl))); ex<-as.numeric(bf)*length(nb)
    pchisq(sum((obs-ex)^2/ex),length(bl)-1,lower.tail=FALSE)})
  mean(rej<alpha)}

stage_data <- function(ds,cfg){
  cc<-fromJSON(file.path(CFGD,cfg),simplifyVector=FALSE)$uq_combat
  samp<-batch<-cond<-character(0)
  for(e in cc$experiments){nm<-e$fname; ct<-unlist(e$ctrl); tr<-unlist(e$treat)
    samp<-c(samp,ct,tr); batch<-c(batch,rep(nm,length(ct)+length(tr))); cond<-c(cond,rep("Control",length(ct)),rep("Treated",length(tr)))}
  dd<-file.path(DATA,paste0(ds,"_data"))
  raw<-rd(file.path(dd,"raw_counts/combined_raw_counts_matrix.csv"))[,samp]; raw[is.na(raw)]<-0
  cbs<-rd(file.path(dd,"combatseq_counts/combined_counts_matrix.csv"))[,samp]
  uqc<-rd(file.path(dd,"uq_combat_counts/combined_counts_matrix.csv"))[,samp]
  qn <-rd(file.path(DATA,"shared/batchqc/staged",paste0(ds,"_combatseq_qnorm.csv")))[,samp]
  g<-Reduce(intersect,list(rownames(raw[filterByExpr(raw,group=cond),]),rownames(cbs),rownames(uqc),rownames(qn)))
  L<-function(m)cpm(m[g,],log=TRUE,prior.count=1)
  list(batch=batch,cond=cond,samp=samp,stages=list(
    list(p="raw",s="raw",X=L(raw)), list(p="A",s="ComBat-seq",X=L(cbs)),
    list(p="A",s="ComBat-seq+qnorm",X=log2(qn[g,]+1)),
    list(p="B",s="UQ+log2",X=uq_log(raw)[g,]), list(p="B",s="UQ+log2+ComBat",X=uqc[g,])))}

rows<-list()
for(cf in list(c("podocyte","experiments_config.json"),c("pec","experiments_config_pec.json"))){
  ds<-cf[1]; D<-stage_data(ds,cf[2]); batch<-D$batch; cond<-D$cond
  names(batch)<-D$samp; mod<-model.matrix(~factor(cond)); cv<-cramerV(batch,cond)
  cat(sprintf("\n[%s] confounding Cramer's V = %.2f (0=balanced)\n",ds,cv))
  for(st in D$stages){ X<-st$X
    ev<-batchqc_explained_variation(X,condition=cond,batch=batch)$explained_variation
    cn<-colnames(ev); bi<-which(cn=="Batch"); ci<-which(cn=="Condition")
    pcs<-batchqc_pca_svd(X,batch,mod)
    nsv<-tryCatch(batchQC_num.sv(X,mod),error=function(e)NA_integer_)
    cr<-tryCatch(batchqc_correlation(X,batch,mod),error=function(e)NULL)
    wb<-NA
    if(!is.null(cr)&&!is.null(cr$carpet)){cm<-cr$carpet; sn<-rownames(cm)
      b2<-setNames(batch,colnames(X))[sn]; ut<-upper.tri(cm); sm<-outer(b2,b2,`==`)
      wb<-median(cm[ut&sm],na.rm=TRUE)-median(cm[ut&!sm],na.rm=TRUE)}
    sh<-tryCatch(batchQC_shapeVariation(X,groups=batch),error=function(e)NULL)
    gv<-function(nm)if(!is.null(sh)&&nm%in%names(sh))signif(as.numeric(sh[nm]),2) else NA
    vb<-mean(ev[,bi]); vc<-mean(ev[,ci]); vr<-max(100-vb-vc,1e-9)
    rows[[length(rows)+1]]<-data.frame(dataset=ds,pipeline=st$p,stage=st$s,cramersV=round(cv,2),
      ev_batch_mean=round(vb,1), ev_batch_med=round(median(ev[,bi]),1), ev_cond_mean=round(vc,1),
      PC1_pctvar=round(pcs[1,1],1), PC1_batchcorr=round(pcs[1,"Batch Correlation"],1),
      PC1_condcorr=round(pcs[1,"Condition Correlation"],1), num_sv=nsv,
      corr_within_minus_between=round(wb,3), shape_skew_p=gv("Skew"), shape_kurt_p=gv("Kurtosis"),
      log_lambda_med=round(lambda_stat(X,batch,cond),2),
      kBET_reject=round(tryCatch(kbet_rate(X,batch),error=function(e)NA),3),
      batch_resid_ratio=round(vb/vr,2))
    cat(sprintf("  %-18s evB=%.0f PC1batch=%.0f nSV=%s loglam=%.2f kBET=%.2f\n",
      paste(st$p,st$s),vb,pcs[1,"Batch Correlation"],nsv,lambda_stat(X,batch,cond),tail(rows,1)[[1]]$kBET_reject))
  }
}
tab<-do.call(rbind,rows)
write.csv(tab,file.path(OUT,"batchqc_full_battery.csv"),row.names=FALSE)
cat("\n================ FULL BatchQC BATTERY ================\n"); print(tab,row.names=FALSE)
cat("\nWritten:",file.path(OUT,"batchqc_full_battery.csv"),"\n")
