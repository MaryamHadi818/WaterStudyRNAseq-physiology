# ============================================================
# Midday Stem Water Potential — Linear Mixed-Effects Model
# WaterStudy RNAseq | Metrosideros polymorpha
# Fixed:  Taxon × Treatment
# Random: Family nested within Taxon (block for shared genetics)
# ============================================================

library(readxl)
library(dplyr)
library(ggplot2)
library(lme4)        # LMM fitting
library(lmerTest)    # Satterthwaite p-values for lmer
library(emmeans)     # marginal means & contrasts
library(ggpubr)      # stat_pvalue_manual
library(rstatix)     # add_xy_position
library(patchwork)   # combine plots

# ── 1. Load & clean ──────────────────────────────────────────
df <- read_excel("Water_potential.xlsx") %>%
  rename(
    WP_bar = `Osmotic potential (kPa or PSI)[Block 5]`,
    Taxon  = Taxon,
    Trt    = Treatment,
    Family = `Seedling family no.`
  ) %>%
  mutate(
    WP_MPa   = -(WP_bar / 10),
    Taxon    = factor(Taxon, levels = c("G","I","L","T")),
    Trt      = factor(Trt,   levels = c("C","D"),
                      labels = c("Control","Drought")),
    Family   = factor(paste0(Taxon, "_F", Family))  # unique family ID
  )

# ── 2. Fit LMM ───────────────────────────────────────────────
# Family nested within Taxon as random intercept
# Accounts for genetic relatedness among seedlings from same mother tree
lmm <- lmer(WP_MPa ~ Taxon * Trt + (1 | Family),
            data = df, REML = TRUE)

cat("===== Linear Mixed-Effects Model =====\n")
cat("Formula: WP_MPa ~ Taxon * Trt + (1 | Family)\n\n")
print(summary(lmm))

# Fixed effects with Satterthwaite df & p-values
cat("\n===== Fixed Effects (Satterthwaite) =====\n")
print(anova(lmm, type = "III", ddf = "Satterthwaite"))

# Random effects variance
cat("\n===== Random Effects (Family) =====\n")
print(VarCorr(lmm))

# ── 3. Marginal means & pairwise contrasts ───────────────────
emm <- emmeans(lmm, ~ Trt | Taxon)
cat("\n===== Estimated Marginal Means (MPa) =====\n")
print(emm)

contrasts <- pairs(emm, adjust = "BH")
cat("\n===== Pairwise: Control vs Drought per Taxon (BH-corrected) =====\n")
print(contrasts)

# ── 4. Effect sizes (Cohen's d from emmeans) ─────────────────
eff <- eff_size(emm, sigma = sigma(lmm), edf = df.residual(lmm))
cat("\n===== Effect Sizes (Cohen's d) =====\n")
print(eff)

# ── 5. Model diagnostics (ggplot-based, no base-R conflict) ──
diag_df <- data.frame(
  fitted   = fitted(lmm),
  residual = residuals(lmm),
  Taxon    = df$Taxon,
  Trt      = df$Trt
)

d1 <- ggplot(diag_df, aes(x = fitted, y = residual, color = Taxon)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_point(alpha = 0.7, size = 2) +
  labs(title = "Residuals vs Fitted", x = "Fitted values", y = "Residuals") +
  theme_classic(base_size = 12)

d2 <- ggplot(diag_df, aes(sample = residual)) +
  stat_qq(color = "steelblue", alpha = 0.7) +
  stat_qq_line(color = "firebrick") +
  labs(title = "QQ Plot — Residuals", x = "Theoretical", y = "Sample") +
  theme_classic(base_size = 12)

ranef_df_diag <- data.frame(
  val    = unlist(ranef(lmm)$Family),
  family = rownames(ranef(lmm)$Family)
)
d3 <- ggplot(ranef_df_diag, aes(sample = val)) +
  stat_qq(color = "darkorange", alpha = 0.7) +
  stat_qq_line(color = "firebrick") +
  labs(title = "QQ Plot — Random Effects (Family)", x = "Theoretical", y = "Sample") +
  theme_classic(base_size = 12)

diag_combined <- d1 + d2 + d3 + plot_layout(ncol = 3)
ggsave("WP_LMM_diagnostics.pdf", diag_combined, width = 12, height = 4.5, device = cairo_pdf)
cat("\nDiagnostic plots saved: WP_LMM_diagnostics.pdf\n")

# ── 6. Predicted means from LMM for plotting ─────────────────
emm_df <- as.data.frame(emm) %>%
  rename(mean = emmean, se = SE, lower = lower.CL, upper = upper.CL) %>%
  mutate(Trt = factor(Trt, levels = c("Control","Drought")))

# Significance labels from contrasts
sig_df <- as.data.frame(contrasts) %>%
  mutate(
    p.adj       = p.value,
    p.adj.signif = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01  ~ "**",
      p.adj < 0.05  ~ "*",
      TRUE          ~ "ns"
    ),
    group1 = "Control",
    group2 = "Drought",
    Taxon  = factor(Taxon, levels = c("G","I","L","T"))
  )

# ── 7. Plot A: LMM estimated marginal means ──────────────────
pal <- c("Control" = "#378ADD", "Drought" = "#D85A30")

# y positions for brackets (above CI upper)
ypos <- tapply(emm_df$upper, emm_df$Taxon, max) + 0.12
sig_df$y.position <- ypos[sig_df$Taxon]
sig_df$xmin       <- as.numeric(factor(sig_df$Taxon, levels = c("G","I","L","T"))) - 0.2
sig_df$xmax       <- as.numeric(factor(sig_df$Taxon, levels = c("G","I","L","T"))) + 0.2

pA <- ggplot(emm_df, aes(x = Taxon, y = mean, color = Trt, group = Trt)) +
  
  # raw data points
  geom_jitter(
    data     = df,
    aes(x = Taxon, y = WP_MPa, color = Trt),
    position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.6),
    size = 1.4, alpha = 0.35, show.legend = FALSE
  ) +
  
  # CI ribbon
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    position = position_dodge(0.6),
    width = 0.18, linewidth = 0.7
  ) +
  
  # LMM estimated marginal means
  geom_point(
    position = position_dodge(0.6),
    size = 3.5, shape = 18
  ) +
  
  # significance brackets
  geom_segment(
    data = sig_df,
    aes(x = xmin, xend = xmax, y = y.position, yend = y.position),
    inherit.aes = FALSE, color = "grey30", linewidth = 0.4
  ) +
  geom_text(
    data = sig_df,
    aes(x = (xmin + xmax) / 2, y = y.position + 0.04, label = p.adj.signif),
    inherit.aes = FALSE, size = 4, color = "grey20"
  ) +
  
  scale_color_manual(values = pal) +
  scale_y_continuous(
    name   = "Midday stem water potential (MPa)",
    limits = c(-4.4, 0.3),
    breaks = seq(-4, 0, by = 0.5)
  ) +
  labs(
    x       = "Taxon",
    color   = "Treatment",
    title   = "LMM estimated marginal means",
    subtitle = "Diamonds = EMM ± 95% CI | dots = raw data"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title       = element_text(size = 13, face = "bold"),
    plot.subtitle    = element_text(size = 10, color = "grey50"),
    legend.position  = "top",
    legend.key.size  = unit(0.5, "cm"),
    panel.grid.major.y = element_line(color = "grey92", linewidth = 0.4),
    axis.text        = element_text(color = "black")
  )

# ── 8. Plot B: Random effects (family intercepts) ────────────
ranef_df <- ranef(lmm)$Family %>%
  tibble::rownames_to_column("Family") %>%
  rename(Intercept = `(Intercept)`) %>%
  arrange(Intercept) %>%
  mutate(
    Family = factor(Family, levels = Family),
    Taxon  = sub("_F.*","", Family)
  )

taxon_pal <- c("G" = "#9FE1CB", "I" = "#85B7EB", "L" = "#FAC775", "T" = "#F4C0D1")

pB <- ggplot(ranef_df, aes(x = Intercept, y = Family, color = Taxon)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_point(size = 2.8) +
  scale_color_manual(values = taxon_pal) +
  labs(
    x        = "Random intercept (MPa)",
    y        = "Family",
    title    = "Random effects",
    subtitle = "Family-level deviation from grand mean",
    color    = "Taxon"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(size = 13, face = "bold"),
    plot.subtitle = element_text(size = 10, color = "grey50"),
    axis.text.y   = element_text(size = 9),
    legend.position = "right"
  )

# ── 9. Combine & save ─────────────────────────────────────────
combined <- pA + pB + plot_layout(widths = c(1.6, 1)) +
  plot_annotation(
    caption = paste0(
      "LMM: WP_MPa ~ Taxon × Treatment + (1 | Family). ",
      "Satterthwaite df. BH-corrected pairwise contrasts.\n",
      "*** p<0.001  ** p<0.01  * p<0.05  ns = not significant"
    ),
    theme = theme(plot.caption = element_text(size = 9, color = "grey50", hjust = 0))
  )

ggsave("WaterPotential_LMM.pdf", combined, width = 12, height = 5.5, device = cairo_pdf)
ggsave("WaterPotential_LMM.png", combined, width = 12, height = 5.5, dpi = 300)

cat("\nFigure saved: WaterPotential_LMM.pdf / .png\n")