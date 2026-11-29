
suppressPackageStartupMessages({library(lme4); library(pbkrtest)})
d <- read.csv("data/ISH_Islr_Am80_subcutaneous.csv")
d$group <- factor(d$group, levels=c("DMSO","AM80")); d$mouse <- factor(d$mouse)
stopifnot(nrow(d)==45, nlevels(d$mouse)==9)
fitone <- function(y) {
  m1 <- lmer(y ~ group + (1|mouse), data=d, REML=TRUE)
  m0 <- lmer(y ~ 1 + (1|mouse), data=d, REML=TRUE)
  kr <- KRmodcomp(m1,m0); s <- summary(m1)$coefficients
  list(m=m1,kr=kr,est=s["groupAM80","Estimate"],se=s["groupAM80","Std. Error"],b0=s["(Intercept)","Estimate"])
}
cat("min_px\tscale\test\tse\tKR_F\tKR_ddf\tKR_p\n")
for (m in c(1,3,5,10)) for (sc in c("raw","log10")) {
  y0 <- d[[paste0("density_min",m)]]
  y <- if (sc=="raw") y0 else log10(pmax(y0, 1))
  r <- fitone(y)
  cat(sprintf("%d\t%s\t%.4f\t%.4f\t%.3f\t%.2f\t%.4g\n", m, sc, r$est, r$se, r$kr$stats$Fstat, r$kr$stats$ddf, r$kr$stats$p.value))
}
cat("\n======== PRIMARY: dot density, min object 3 px, log10 scale ========\n")
r <- fitone(log10(pmax(d$density_min3,1)))
print(summary(r$m)); print(r$kr)
tc <- qt(0.975, r$kr$stats$ddf)
cat(sprintf("fold-change = %.2f  (95%% CI %.2f - %.2f)\n", 10^r$est, 10^(r$est-tc*r$se), 10^(r$est+tc*r$se)))
cat(sprintf("model-estimated density: DMSO %.0f  AM80 %.0f dots/mm2\n", 10^r$b0, 10^(r$b0+r$est)))
vc <- as.data.frame(VarCorr(r$m)); cat(sprintf("ICC = %.4f\n", vc$vcov[1]/sum(vc$vcov)))
cat(sprintf("Shapiro-Wilk residuals p = %.4f\n", shapiro.test(residuals(r$m))$p.value))
cat("\n-- descriptive (min 3 px) --\n")
for (g in c("DMSO","AM80")) {
  v <- d$density_min3[d$group==g]
  mm <- tapply(d$density_min3[d$group==g], droplevels(d$mouse[d$group==g]), mean)
  cat(sprintf("%s: field mean %.0f  (range %.0f-%.0f);  mouse means %s;  geom-mean of mouse means %.0f\n",
      g, mean(v), min(v), max(v), paste(round(mm), collapse=", "), exp(mean(log(mm)))))
}
cat("\n-- median dot size (px) --\n"); print(tapply(d$median_dot_px, d$group, summary))
