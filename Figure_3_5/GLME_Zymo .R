library(readxl)
library(dplyr)
library(lme4)
library(lmerTest)
library(emmeans)
library(ggplot2)

df <- read_excel(
  "/Volumes/MCC/Live Scope/Analysis_Output/MCC/Zymosan/Zymo_GLME.xlsx",
  sheet = "Data_Tidy"
) %>%
  mutate(
    Genotype = factor(Genotype, levels = c("WT","HET","KO")),
    Set      = factor(Set),
    Well     = factor(Well),
    WellUID  = interaction(Set, Genotype, Well, drop = TRUE)  # unique physical well
  ) %>%
  filter(!is.na(Value))

# Model: Value ~ Genotype + (1 | Set) + (1 | WellUID)
model <- lmer(Value ~ Genotype + (1 | Set) + (1 | WellUID),
              data = df, REML = TRUE)

isSingular(model)   # quick check; FALSE is what you want

anova_out <- anova(model, ddf = "Satterthwaite")
emm       <- emmeans(model, ~ Genotype, lmer.df = "satterthwaite")
emm_df    <- as.data.frame(summary(emm))
pairs_out <- as.data.frame(contrast(emm, method = "pairwise", adjust = "tukey"))
vc        <- as.data.frame(VarCorr(model))

out_txt <- "/Volumes/MCC/Live Scope/Analysis_Output/MCC/Zymosan/GLME_Zymo_results.txt"

sink(out_txt)
cat("LMM — Zymosan |", format(Sys.time(), "%Y-%m-%d"), "\n\n")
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

par(mfrow = c(1,2))
plot(model, main = "Residuals vs Fitted")
qqnorm(resid(model), main = "Normal Q-Q"); qqline(resid(model))
par(mfrow = c(1,1))

ggplot() +
  geom_jitter(data = df,
              aes(x = Genotype, y = Value, colour = Genotype),
              width = 0.15, alpha = 0.4, size = 1.5) +
  geom_pointrange(data = emm_df,
                  aes(x = Genotype, y = emmean,
                      ymin = lower.CL, ymax = upper.CL),
                  size = 0.8, colour = "black") +
  scale_colour_manual(values = c(WT = "#4472C4", HET = "#ED7D31", KO = "#A9D18E")) +
  labs(title    = "Zymosan — bead count per cell",
       subtitle = "Points: individual fields; bar: EMM ± 95% CI",
       y = "Zymo bead count per cell", x = NULL) +
  theme_classic(base_size = 13) +
  theme(legend.position = "none")
