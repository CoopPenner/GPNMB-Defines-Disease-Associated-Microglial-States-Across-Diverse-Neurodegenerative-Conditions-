library(readxl)
library(dplyr)
library(lme4)
library(lmerTest)
library(emmeans)
library(ggplot2)

df <- read_excel(
  "/Volumes/MCC/Live Scope/Analysis_Output/MCC/ABeta/Quants_Abeta_GLME.xlsx",
  sheet = "Data_1uM_Tidy"
) %>%
  mutate(
    Genotype = factor(Genotype, levels = c("WT","HET","KO")),
    Set      = factor(Set),
    Well     = factor(Well),
    WellUID  = interaction(Set, Genotype, Well, drop = TRUE)  # unique physical well
  ) %>%
  filter(!is.na(Value_1uM))

# Model: Value_1uM ~ Genotype + (1 | Set) + (1 | WellUID)
model <- lmer(Value_1uM ~ Genotype + (1 | Set) + (1 | WellUID),
              data = df, REML = TRUE)

isSingular(model)   # quick check; FALSE is what you want

anova_out <- anova(model, ddf = "Satterthwaite")
emm       <- emmeans(model, ~ Genotype, lmer.df = "satterthwaite")
emm_df    <- as.data.frame(summary(emm))
pairs_out <- as.data.frame(contrast(emm, method = "pairwise", adjust = "tukey"))
vc        <- as.data.frame(VarCorr(model))

out_txt <- "/Volumes/MCC/Live Scope/Analysis_Output/MCC/ABeta/GLME_Abeta_1uM_results.txt"

sink(out_txt)
cat("LMM — ABeta 1uM |", format(Sys.time(), "%Y-%m-%d"), "\n\n")
cat("Model: linear mixed-effects model (lmer), fixed effect = Genotype (WT/HET/KO),\n")
cat("random intercepts for experiment (Set) and for each physical well\n")
cat("(unique Set x Genotype x Well); fields are the observation level.\n")
cat("Genotype significance tested by F-test with Satterthwaite degrees of freedom.\n")
cat("Pairwise comparisons by estimated marginal means with Tukey correction.\n\n")
cat("Genotype effect: F =", round(anova_out$`F value`, 2), "| p =", format.pval(anova_out$`Pr(>F)`, digits=3), "\n\n")
cat("Pairwise contrasts (Tukey):\n")
print(pairs_out[, c("contrast","estimate","SE","df","t.ratio","p.value")])
cat("\nVariance components:\n")
print(vc[, c("grp","vcov","sdcor")])
sink()
sink()