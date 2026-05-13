# WaterStudyRNAseq-physiology

Physiological analyses for the *Metrosideros polymorpha* water-stress RNA-seq manuscript (*New Phytologist*, in prep). Covers midday stem water potential measurements across 4 taxa (G, I, L, T) under Control and Drought treatments.

## Study design
Midday stem water potential (Ψ, MPa) measured in the common-garden experiment. Values converted from bar: `Ψ_MPa = -(WP_bar / 10)`.

| Factor | Levels |
|--------|--------|
| Taxon | G (dry/Hawaiʻi) · I (wet/Hawaiʻi) · L (dry/Oʻahu) · T (wet/Oʻahu) |
| Treatment | Control (C) · Drought (D) |

**Input file:** `Water_potential.xlsx` (columns: `Osmotic potential (kPa or PSI)[Block 5]`, `Taxon`, `Treatment`, `Seedling family no.`)

---

## Repository structure

```
WaterStudyRNAseq-physiology/
├── water_potential_lmm.R      # Statistical model (run first)
└── water_potential_figure.R   # Publication figure (run second)
```

---

## Scripts

### `water_potential_lmm.R` — Linear mixed-effects model
**Packages:** `lme4`, `lmerTest`, `emmeans`

**Model:** `WP_MPa ~ Taxon × Treatment + (1 | Family)`

- Fixed effects: Taxon, Treatment, Taxon × Treatment interaction
- Random effect: Family nested within Taxon (blocks shared genetics among seedlings from the same mother tree)
- P-values via Satterthwaite approximation (`lmerTest`)
- Post-hoc: pairwise Control vs. Drought per taxon with BH correction (`emmeans`)
- Effect sizes: Cohen's *d* from estimated marginal means
- Diagnostic plots: residuals vs. fitted, Q-Q plot

**Output:** Printed model summary, ANOVA table, marginal means, contrasts, effect sizes; diagnostic PDF.

### `water_potential_figure.R` — Publication figure
**Packages:** `ggplot2`, `ggpubr`, `rstatix`, `emmeans`

Grouped bar chart (Taxon × Treatment) with:
- Raw data points (jittered, semi-transparent)
- Mean bars with SE error bars
- BH-corrected significance brackets (Control vs. Drought per taxon)
- Color palette: Control = `#378ADD` (blue) · Drought = `#D85A30` (coral)

**Uses two-way ANOVA** (without family random effect) for bracket significance labels — consistent with how physiological figures are typically presented in the literature.

---

## Usage

```r
# 1. Fit the statistical model and inspect output
source("water_potential_lmm.R")

# 2. Generate the figure
source("water_potential_figure.R")
# → saves water_potential_figure.pdf (or .png, adjust ggsave call)
```

Both scripts expect `Water_potential.xlsx` in the working directory.

---

## Dependencies

```r
install.packages(c("readxl", "dplyr", "ggplot2",
                   "lme4", "lmerTest", "emmeans",
                   "ggpubr", "rstatix", "patchwork"))
```
