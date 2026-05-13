# ============================================================
# Midday Stem Water Potential — WaterStudy RNAseq
# Taxon × Treatment (Control vs. Drought)
# Units: MPa (bar ÷ 10, expressed as negative pressure)
# ============================================================

library(readxl)
library(dplyr)
library(ggplot2)
library(ggpubr)      # stat_compare_means / significance brackets
library(rstatix)     # pipe-friendly stats
library(emmeans)     # two-way ANOVA post-hoc

# ── 1. Load & clean ──────────────────────────────────────────
df <- read_excel("Water_potential.xlsx") %>%
  rename(
    WP_bar  = `Osmotic potential (kPa or PSI)[Block 5]`,
    Taxon   = Taxon,
    Trt     = Treatment
  ) %>%
  mutate(
    WP_MPa  = -(WP_bar / 10),          # convert bar → MPa, negative sign
    Taxon   = factor(Taxon, levels = c("G","I","L","T")),
    Trt     = factor(Trt,   levels = c("C","D"),
                     labels = c("Control","Drought"))
  )

# ── 2. Two-way ANOVA ─────────────────────────────────────────
aov_model <- aov(WP_MPa ~ Taxon * Trt, data = df)
cat("===== Two-way ANOVA =====\n")
print(summary(aov_model))

# Post-hoc: pairwise comparisons within each taxon (C vs D)
emm <- emmeans(aov_model, ~ Trt | Taxon)
cat("\n===== Post-hoc: Control vs Drought within each Taxon =====\n")
print(pairs(emm, adjust = "BH"))

# ── 3. Summary stats for plot ────────────────────────────────
sum_df <- df %>%
  group_by(Taxon, Trt) %>%
  summarise(
    mean = mean(WP_MPa),
    sd   = sd(WP_MPa),
    se   = sd / sqrt(n()),
    n    = n(),
    .groups = "drop"
  )

# ── 4. Significance brackets (C vs D per taxon) ─────────────
stat_df <- df %>%
  group_by(Taxon) %>%
  t_test(WP_MPa ~ Trt, var.equal = FALSE) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance(p.col = "p.adj", cutpoints = c(0, .001, .01, .05, 1),
                   symbols = c("***","**","*","ns")) %>%
  add_xy_position(x = "Taxon", dodge = 0.8)

# Manual y positions for brackets (above error bars)
stat_df <- stat_df %>%
  mutate(y.position = c(-0.55, -1.50, -1.75, -3.10))  # tweak if needed

# ── 5. Plot ──────────────────────────────────────────────────
pal <- c("Control" = "#378ADD", "Drought" = "#D85A30")

p <- ggplot(sum_df, aes(x = Taxon, y = mean, fill = Trt)) +

  # jittered raw points (from original df)
  geom_jitter(
    data     = df,
    aes(x = Taxon, y = WP_MPa, color = Trt),
    position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
    size = 1.5, alpha = 0.4, show.legend = FALSE
  ) +

  # bars
  geom_bar(
    stat     = "identity",
    position = position_dodge(0.8),
    width    = 0.65,
    alpha    = 0.85,
    color    = NA
  ) +

  # error bars (±SE)
  geom_errorbar(
    aes(ymin = mean - se, ymax = mean + se),
    position = position_dodge(0.8),
    width    = 0.2,
    linewidth = 0.6,
    color    = "grey30"
  ) +

  # significance brackets
  stat_pvalue_manual(
    stat_df,
    label          = "p.adj.signif",
    tip.length     = 0.01,
    bracket.size   = 0.4,
    hide.ns        = FALSE,
    color          = "grey20",
    size           = 4
  ) +

  scale_fill_manual(values = pal)  +
  scale_color_manual(values = pal) +
  scale_y_continuous(
    name   = "Midday stem water potential (MPa)",
    limits = c(-4.2, 0),
    breaks = seq(-4, 0, by = 0.5)
  ) +

  labs(
    x    = "Taxon",
    fill = "Treatment",
    caption = "Bars = mean ± SE; dots = individual plants (n = 10/group).\nSignificance: Welch t-test, BH-corrected. *** p<0.001, ** p<0.01, * p<0.05"
  ) +

  theme_classic(base_size = 13) +
  theme(
    axis.title       = element_text(size = 13),
    axis.text        = element_text(size = 12, color = "black"),
    legend.title     = element_text(size = 12),
    legend.text      = element_text(size = 11),
    legend.position  = "top",
    legend.key.size  = unit(0.55, "cm"),
    plot.caption     = element_text(size = 9, color = "grey50", hjust = 0),
    panel.grid.major.y = element_line(color = "grey92", linewidth = 0.4)
  )

print(p)

# ── 6. Save ──────────────────────────────────────────────────
ggsave("WaterPotential_midday.pdf",  p, width = 7, height = 5.5, device = cairo_pdf)
ggsave("WaterPotential_midday.png",  p, width = 7, height = 5.5, dpi = 300)
cat("\nFigure saved: WaterPotential_midday.pdf / .png\n")
