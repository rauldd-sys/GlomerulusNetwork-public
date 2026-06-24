#!/usr/bin/env Rscript
# Bachelor-level figures for the GLMM-justification report. Two figures only:
#   fig1_grouping.png  — pass rate varies hugely between experiments + where the variance comes from
#   fig2_modelfit.png  — adding the experiment grouping massively improves model fit (AIC + LRT)
# Base R graphics. Rscript glmm_justification_figures.R
.libPaths(c("/users/biocomp/duran/Rlibs", .libPaths()))
suppressMessages(library(lme4))
ctrl <- glmerControl(optimizer="bobyqa", optCtrl=list(maxfun=3e5))
outdir <- "/projects/mending/Raul/GlomerulusNetwork/models/promising_cross_exp/glmm_justification"
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
EXP <- "#2c7fb8"; MOD <- "#d95f0e"; RES <- "#cccccc"
rd <- function(cell){ root <- ifelse(cell=="pec","Sweep_PEC","Sweep_Podocyte")
  d <- read.csv(sprintf("/projects/mending/Raul/%s/signfix_matrix/longtable_%s.csv", root, cell))
  for(v in c("model","experiment")) d[[v]] <- factor(d[[v]]); d }
dp <- rd("pod"); de <- rd("pec")
fit <- function(d) glmer(passed~1+(1|model)+(1|experiment), data=d, family=binomial, control=ctrl)
mp <- fit(dp); me <- fit(de)
vparts <- function(m){ v <- setNames(as.data.frame(VarCorr(m))$vcov, as.data.frame(VarCorr(m))$grp)
  c(Experiment=unname(v["experiment"]), Model=unname(v["model"]), Residual=pi^2/3) }
pct <- function(v) 100*v/sum(v)

## ---------- FIG 1 : the data are grouped ----------
png(file.path(outdir,"fig1_grouping.png"), width=2500, height=1050, res=210)
par(mfrow=c(1,2), mar=c(4.5,4.5,3.5,1))
# A: per-experiment pass rate (sorted) for both cells
rp <- sort(tapply(dp$passed, dp$experiment, mean)); re <- sort(tapply(de$passed, de$experiment, mean))
plot(NA, xlim=c(0,1), ylim=c(0, max(length(rp),length(re))+1), xlab="Pass rate of the experiment (fraction of models that pass)",
     ylab="Experiments (sorted)", main="A  Between-experiment variation in pass rate")
points(rp, seq_along(rp), pch=19, col=EXP); points(re, seq_along(re), pch=17, col=MOD)
abline(v=mean(dp$passed), col=EXP, lty=2); abline(v=mean(de$passed), col=MOD, lty=2)
legend("bottomright", c(sprintf("POD (%d experiments)",length(rp)), sprintf("PEC (%d experiments)",length(re)),
       "overall pass rate"), pch=c(19,17,NA), lty=c(NA,NA,2), col=c(EXP,MOD,"grey40"), bty="n", cex=0.85)
# B: variance breakdown
M <- cbind(POD=pct(vparts(mp)), PEC=pct(vparts(me)))
bp <- barplot(M, col=c(EXP,MOD,RES), ylab="Share of total variation (%)",
              main="B  Intraclass correlation", ylim=c(0,100))
for(j in 1:2){ y<-cumsum(M[,j]); mid<- y-M[,j]/2
  text(bp[j], mid, sprintf("%s\n%.0f%%", rownames(M), M[,j]), cex=0.8, col=c("white","black","grey25")) }
dev.off()

## ---------- FIG 2 : adding the grouping improves fit ----------
aic_set <- function(d){ g0<-glm(passed~1,family=binomial,data=d)
  mE<-glmer(passed~1+(1|experiment),data=d,family=binomial,control=ctrl)
  mME<-glmer(passed~1+(1|model)+(1|experiment),data=d,family=binomial,control=ctrl)
  c("Ordinary\nregression"=AIC(g0), "+ experiment\ngrouping"=AIC(mE), "+ experiment\n+ model"=AIC(mME)) }
ap <- aic_set(dp); ae <- aic_set(de)
png(file.path(outdir,"fig2_modelfit.png"), width=2500, height=1050, res=210)
par(mfrow=c(1,2), mar=c(5,4.8,3.5,1))
labs <- c(POD="Podocyte", PEC="PEC")
for(cell in c("POD","PEC")){ a <- if(cell=="POD") ap else ae
  bp <- barplot(a, col=c(RES,EXP,MOD), ylab="AIC  (lower = better fit)", ylim=c(0,max(a)*1.12),
                main=labs[[cell]], cex.names=0.85)
  text(bp, a, round(a), pos=3, cex=0.85)
}
dev.off()
cat("wrote:\n"); print(list.files(outdir, pattern="png$"))
cat("\nvariance % POD:", round(pct(vparts(mp)),1), "\nvariance % PEC:", round(pct(vparts(me)),1), "\n")
cat("AIC POD:", round(ap), "\nAIC PEC:", round(ae), "\n")
