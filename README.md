# Bayesian Longitudinal Models for Reaction Time

**Random intercepts and slopes in the `sleepstudy` data**
STAT 4411 Project · Fall 2026 · Memorial University of Newfoundland

**Authors:** Stanley Ahamefula Chibuzor · Patrick Uvwie

---

## Overview

How much does mean reaction time change over days of sleep restriction, how much do
participants differ in that change, and does allowing those differences improve
prediction for a *new* participant?

We answer this with two Bayesian linear mixed-effects models fit in Stan to 180
repeated measurements from 18 participants (`lme4::sleepstudy`, from Belenky et al., 2003):

| Model | Description |
|-------|-------------|
| **RI** | Random intercept per participant, one shared slope |
| **RS** | Random intercept **and** random slope per participant, with correlation ρ |

## Key results

Random-slope (RS) model, 10 recorded days, 95% credible intervals:

| Parameter | Posterior mean | 95% CrI |
|-----------|---------------:|---------|
| Baseline mean α (ms) | 271.8 | [256.2, 287.0] |
| Population slope β (ms/day) | 10.39 | [7.24, 13.54] |
| Between-participant slope SD τ₁ (ms/day) | 6.36 | [4.14, 9.45] |
| Between-participant baseline SD τ₀ (ms) | 30.2 | [19.9, 44.6] |
| Residual SD σ (ms) | 25.8 | [23.1, 29.0] |
| Correlation ρ | 0.35 | [-0.16, 0.76] |

**Findings**

- **Slopes vary across people.** Exact leave-one-participant-out ELPD improves by
  **18.77** for RS over RI (paired SE 12.51), and RS is favoured for 16 of 18
  participants. The evidence for better prediction is real but modest.
- **RI under-fits.** Posterior predictive checks show RI cannot reproduce the observed
  spread of individual slopes, while RS can.
- **Robust to priors and data choices.** Halving or doubling the prior scales barely
  moves β (about 10.4 ms/day), and refitting on days 2 to 9 only gives a slightly
  larger slope (11.3 ms/day).
- **Good recovery.** On 24 simulated datasets, 95% intervals covered the true value in
  21 to 24 of 24 runs for every parameter.
- **Cross-checks agree.** A frequentist REML fit (`lme4`) and a hand-coded Gibbs
  sampler give a population slope near 10.4 to 10.5 ms/day.
- **Published results reproduced.** We reproduce Table 3 of Sorensen et al. (2016)
  (crossed subject and item random intercepts).

## Methods

- Hierarchical models in **Stan** via `rstan`, with weakly informative half-*t* priors
  on the variance parameters (Gelman, 2006)
- Convergence diagnostics (R-hat, bulk and tail ESS, divergences) with `posterior`
- Model comparison by exact leave-one-participant-out CV, PSIS-LOO and WAIC (`loo`)
- Posterior predictive checks, prior sensitivity analysis, and a days 2 to 9 refit
- Simulation study of parameter recovery
- Optional hand-coded **Gibbs sampler** with conjugate inverse-gamma variance priors
  (independent random effects, so a different model from the main RS fit)

## Repository contents

```
.
├── README.md
├── STAT4411_all_code.R                    # all R code in one file (see below)
├── STAT4411_Report.Rmd                    # report source (self-contained)
├── STAT4411_Report.pdf                    # 7-page report
├── STAT4411_Slides.pdf                    # 8-slide deck
├── STAT4411_Research_Presentation.mp4     # recorded talk
└── Analysis_Results/                      # CSV outputs, figures, sessionInfo.txt
```

`STAT4411_all_code.R` is organised in four parts:

1. **Stan analysis:** model fitting, diagnostics, LOO, predictive checks, sensitivity, simulation, tutorial reproduction
2. **Figures:** writes the PDF figures to `Analysis_Results/`
3. **Gibbs sampler:** optional conjugate demonstration
4. **Report table helpers:** also embedded in the Rmd

## Reproducing the analysis

**Requirements:** R (4.3.3 or later tested), a C++ toolchain for `rstan`, and a LaTeX
installation (for example TinyTeX) to knit the PDF.

```r
install.packages(c("rstan", "posterior", "loo", "lme4", "ggplot2", "rmarkdown"))
```

From the repository folder:

```bash
# 1. Refit everything and regenerate Analysis_Results/ (takes a while)
Rscript STAT4411_all_code.R

# 2. Knit the report
Rscript -e 'rmarkdown::render("STAT4411_Report.Rmd")'
```

You do **not** need step 1 to knit the report, because the committed CSVs and figures in
`Analysis_Results/` are enough. All random seeds are fixed, so a rerun reproduces the
submitted results. `Analysis_Results/sessionInfo.txt` records the original run.

## Data and attribution

- **Reaction-time data:** `sleepstudy` from the `lme4` package (Belenky et al., 2003).
- **Reading-time data for the tutorial reproduction:** Gibson and Wu head-noun
  observations from [BayesLMMTutorial](https://github.com/vasishth/BayesLMMTutorial)
  by Shravan Vasishth, used under the MIT License (Copyright (c) 2015 Shravan Vasishth).
  The full licence text is kept in the header of `STAT4411_all_code.R`.

## References

- Bates, D., Mächler, M., Bolker, B., & Walker, S. (2015). Fitting linear mixed-effects
  models using lme4. *Journal of Statistical Software, 67*(1), 1–48.
  [doi:10.18637/jss.v067.i01](https://doi.org/10.18637/jss.v067.i01)
- Belenky, G., et al. (2003). Patterns of performance degradation and restoration during
  sleep restriction and subsequent recovery: A sleep dose-response study.
  *Journal of Sleep Research, 12*(1), 1–12.
  [doi:10.1046/j.1365-2869.2003.00337.x](https://doi.org/10.1046/j.1365-2869.2003.00337.x)
- Gelman, A. (2006). Prior distributions for variance parameters in hierarchical models.
  *Bayesian Analysis, 1*(3), 515–534.
  [doi:10.1214/06-BA117A](https://doi.org/10.1214/06-BA117A)
- Sorensen, T., Hohenstein, S., & Vasishth, S. (2016). Bayesian linear mixed models using
  Stan: A tutorial for psychologists, linguists, and cognitive scientists.
- Vehtari, A., Gelman, A., & Gabry, J. (2017). Practical Bayesian model evaluation using
  leave-one-out cross-validation and WAIC. *Statistics and Computing, 27*, 1413–1432.
  [doi:10.1007/s11222-016-9696-4](https://doi.org/10.1007/s11222-016-9696-4)
