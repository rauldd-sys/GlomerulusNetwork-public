#!/usr/bin/env Rscript
# Power-curve figure: P(detect model random-effect) vs number of validation experiments,
# one line per target model-ICC, per cell. Marks current N and the 80% threshold.
# Data from glmm_power_sim.R (workflow grid + fills). Base R graphics.
outdir <- "/projects/mending/Raul/GlomerulusNetwork/models/promising_cross_exp/glmm_justification"
COL <- c("0.014"="#d95f0e", "0.05"="#2c7fb8", "0.10"="#1a9850")
grid <- list(
  POD = list(current=31, n=c(14,31,45,60,120),
             icc=list("0.014"=c(.25,.608,.883,.992,1), "0.05"=c(.917,1,1,1,1), "0.10"=c(1,1,1,1,1))),
  PEC = list(current=14, n=c(14,31,45,60,90,120),
             icc=list("0.014"=c(.20,.50,.842,.942,1,1), "0.05"=c(.892,1,1,1,1,1), "0.10"=c(.992,1,1,1,1,1))))
cross80 <- function(n, p){ i <- which(p>=0.8)[1]; if(is.na(i)) return(NA); if(i==1) return(n[1])
  x0<-n[i-1];x1<-n[i];y0<-p[i-1];y1<-p[i]; round(x0+(0.8-y0)*(x1-x0)/(y1-y0)) }

png(file.path(outdir,"fig_power_experiments.png"), width=2500, height=1100, res=210)
par(mfrow=c(1,2), mar=c(4.6,4.6,3.2,1))
for(cell in c("POD","PEC")){
  G <- grid[[cell]]
  plot(NA, xlim=c(10, 125), ylim=c(0,1.02), xlab="Number of validation experiments",
       ylab="Power to detect a model effect", main=cell)
  abline(h=0.8, lty=3, col="grey50"); abline(v=G$current, lty=2, col="grey40")
  text(G$current, 0.03, sprintf("current (%d)", G$current), srt=90, pos=4, cex=0.72, col="grey30")
  text(123, 0.815, "80%", pos=2, cex=0.72, col="grey40")
  for(k in names(G$icc)){
    p <- G$icc[[k]]; lines(G$n, p, col=COL[k], lwd=2.5); points(G$n, p, col=COL[k], pch=19, cex=1.1)
    xc <- cross80(G$n, p)
    if(!is.na(xc) && xc>min(G$n)) points(xc, 0.8, pch=4, cex=1.4, lwd=2.5, col=COL[k])
  }
  legend("bottomright", c("ICC 0.014 (observed, negligible)","ICC 0.05 (meaningful threshold)","ICC 0.10 (substantial)"),
         col=COL, lwd=2.5, pch=19, bty="n", cex=0.82)
}
dev.off()
cat("80% crossings (experiments):\n")
for(cell in c("POD","PEC")) for(k in names(grid[[cell]]$icc))
  cat(sprintf("  %s ICC=%s : %s\n", cell, k, cross80(grid[[cell]]$n, grid[[cell]]$icc[[k]])))
cat("wrote", file.path(outdir,"fig_power_experiments.png"), "\n")
