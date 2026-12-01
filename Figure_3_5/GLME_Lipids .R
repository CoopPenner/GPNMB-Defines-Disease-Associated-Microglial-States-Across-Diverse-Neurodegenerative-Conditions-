library(readxl)
library(dplyr)
library(lme4)
library(lmerTest)
library(emmeans)

run_glme <- function(xlsx_path, label, out_txt) {
  df <- read_excel(xlsx_path, sheet="Data_Tidy") %>%
    mutate(Genotype=factor(Genotype, levels=c("WT","HET","KO")),
           Set=factor(Set), Well=factor(Well),
           WellUID=interaction(Set, Genotype, Well, drop=TRUE)) %>%  # unique physical well
    filter(!is.na(Value))
  
  # Model: Value ~ Genotype + (1 | Set) + (1 | WellUID)
  model     <- lmer(Value ~ Genotype + (1|Set) + (1|WellUID), data=df, REML=TRUE)
  anova_out <- anova(model, ddf="Satterthwaite")
  emm       <- emmeans(model, ~Genotype, lmer.df="satterthwaite")
  pairs_out <- as.data.frame(contrast(emm, method="pairwise", adjust="tukey"))
  vc        <- as.data.frame(VarCorr(model))
  
  sink(out_txt)
  on.exit(sink(), add=TRUE)   # closes the sink even if something errors
  cat("LMM —", label, "|", format(Sys.time(), "%Y-%m-%d"), "\n\n")
  cat("Model: linear mixed-effects model (lmer), fixed effect = Genotype (WT/HET/KO),\n")
  cat("random intercepts for experiment (Set) and for each physical well\n")
  cat("(unique Set x Genotype x Well); fields are the observation level.\n")
  cat("Genotype significance tested by F-test with Satterthwaite degrees of freedom.\n")
  cat("Pairwise comparisons by estimated marginal means with Tukey correction.\n\n")
  cat("Genotype effect: F =", round(anova_out$`F value`,2), "| p =", format.pval(anova_out$`Pr(>F)`, digits=3), "\n\n")
  cat("Pairwise contrasts (Tukey):\n")
  print(pairs_out[, c("contrast","estimate","SE","df","t.ratio","p.value")])
  cat("\nVariance components:\n")
  print(vc[, c("grp","vcov","sdcor")])
  cat("\nSingular fit:", isSingular(model), "\n")
  
  invisible(model)
}

m_c16 <- run_glme(
  "/Volumes/MCC/Live Scope/Analysis_Output/MCC/Lipids/C16_GLME.xlsx",
  "C16 Intensity (raw)",
  "/Volumes/MCC/Live Scope/Analysis_Output/MCC/Lipids/GLME_C16_results.txt"
)

m_plin2 <- run_glme(
  "/Volumes/MCC/Live Scope/Analysis_Output/MCC/Lipids/PLIN2_GLME.xlsx",
  "PLIN2 Intensity (raw)",
  "/Volumes/MCC/Live Scope/Analysis_Output/MCC/Lipids/GLME_PLIN2_results.txt"
)
