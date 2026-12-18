suppressMessages(library(lme4))
CALL <- c("LED","Sound","Vibration"); FEED <- c("Voice","Button","Gesture")
d <- read.csv("data/analysis_144.csv", fileEncoding="UTF-8-BOM")
d$calling <- factor(d$calling, CALL); d$feedback <- factor(d$feedback, FEED)
d$participant <- factor(d$participant); d$scenario <- factor(d$scenario)
f <- function(y) as.formula(paste(y,"~ calling * feedback + (1|participant) + (1|scenario)"))
m_t <- lmer(f("tct"), d, REML=TRUE); m_d <- lmer(f("dlat"), d, REML=TRUE)
for (nm in c("tct","dlat")) {
  m <- if (nm=="tct") m_t else m_d
  r <- resid(m, type="pearson"); re <- ranef(m)
  cat(sprintf("%s: resid skew %+.2f  SW W=%.3f p=%.3g | part W=%.3f p=%.3f | scen W=%.3f p=%.3f\n",
     nm, mean(scale(r)^3), shapiro.test(r)$statistic, shapiro.test(r)$p.value,
     shapiro.test(re$participant[,1])$statistic, shapiro.test(re$participant[,1])$p.value,
     shapiro.test(re$scenario[,1])$statistic, shapiro.test(re$scenario[,1])$p.value))
}
emit <- function(name,w,h,expr){for(dev in c("png","pdf")){
  if(dev=="png") png(sprintf("figures/%s.png",name),width=w,height=h,units="in",res=600)
  else pdf(sprintf("figures/%s.pdf",name),width=w,height=h)
  expr(); dev.off()}}
emit("Figure_S3", 6.9, 4.6, function() {
  par(mfrow=c(2,3), mar=c(4,4,2.2,1), cex=0.75, mgp=c(2.3,0.8,0))
  CM <- 1.0; CL <- 1.0; CA <- 1.0
  for (nm in c("tct","dlat")) {
    m <- if (nm=="tct") m_t else m_d
    lab <- if (nm=="tct") "Completion time" else "Decision latency"
    r <- resid(m, type="pearson")
    plot(fitted(m), r, xlab="Fitted value (s)", ylab="Pearson residual",
         main=paste(lab,"\nresiduals vs fitted"), pch=16, col="#00000066",
         cex.main=CM, cex.lab=CL, cex.axis=CA)
    abline(h=0, lty=2)
    qqnorm(r, main=paste(lab,"\nresidual Q-Q"), xlab="Theoretical quantile",
           ylab="Sample quantile", pch=16, col="#00000066",
           cex.main=CM, cex.lab=CL, cex.axis=CA); qqline(r, lty=2)
    re <- ranef(m)$participant[,1]
    qqnorm(re, main=paste(lab,"\nparticipant intercepts"), xlab="Theoretical quantile",
           ylab="Sample quantile", pch=16, col="#00000066",
           cex.main=CM, cex.lab=CL, cex.axis=CA); qqline(re, lty=2)
  }
})
cat("done\n")
