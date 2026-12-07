# STAT 4411 - all R code in one file
# Run from the folder that will hold Analysis_Results/ with Rscript STAT4411_all_code.R
# R packages: rstan, posterior, loo, lme4, ggplot2 (RStan needs a C++ toolchain).
# Parts: 1 Stan analysis, 2 figures (inlined from STAT4411_figures.R),
#        3 optional Gibbs sampler, 4 report table helpers (used by the Rmd).

# ======================================================================
# PART 1: MAIN STAN ANALYSIS (was STAT4411_analysis.R)
# ======================================================================
# Run from this directory with Rscript STAT4411_all_code.R.
# R packages: rstan, posterior, loo, lme4, ggplot2. RStan requires a C++ toolchain.
suppressPackageStartupMessages({
  library(rstan)
  library(posterior)
  library(loo)
  library(lme4)
  library(ggplot2)
})
options(mc.cores = min(4L, parallel::detectCores()))
rstan_options(auto_write = TRUE)
dir.create("Analysis_Results", showWarnings = FALSE)
out <- function(data, name) write.csv(data, file.path("Analysis_Results", name), row.names = FALSE)
pars <- c("alpha", "beta", "sigma", "tau0", "tau1", "rho")
model <- stan_model(model_name = "longitudinal", model_code = "
data {
  int<lower=1> J;
  int<lower=3> T;
  int<lower=0, upper=1> varying_slope;
  real x_bar;
  real<lower=0> x_norm;
  vector[J] level;
  vector[J] trend;
  real<lower=0> residual_ss;
  real<lower=0> prior_scale;
}
parameters {
  real alpha;
  real beta;
  real<lower=0> sigma;
  real<lower=0> tau0;
  vector<lower=0>[varying_slope] slope_sd;
  vector<lower=-1, upper=1>[varying_slope] slope_cor;
}
transformed parameters {
  real tau1;
  real rho;
  real cross;
  matrix[2, 2] V;
  matrix[2, 2] L;
  vector[2] mu;
  tau1 = 0;
  rho = 0;
  if (varying_slope == 1) {
    tau1 = slope_sd[1];
    rho = slope_cor[1];
  }
  cross = rho * tau0 * tau1;
  // Covariance of the two orthonormal coordinates after integrating out b.
  V[1, 1] = square(sigma) + T * (square(tau0) + 2 * x_bar * cross
                                  + square(x_bar * tau1));
  V[2, 2] = square(sigma) + square(x_norm * tau1);
  V[1, 2] = sqrt(T) * x_norm * (cross + x_bar * square(tau1));
  V[2, 1] = V[1, 2];
  L = cholesky_decompose(V);
  mu[1] = sqrt(T) * (alpha + x_bar * beta);
  mu[2] = x_norm * beta;
}
model {
  alpha ~ normal(250, 100);
  beta ~ normal(0, 20);
  sigma ~ student_t(4, 0, 40 * prior_scale);
  tau0 ~ student_t(4, 0, 40 * prior_scale);
  slope_sd ~ student_t(4, 0, 10 * prior_scale);
  // In two dimensions LKJ(2) gives p(rho) proportional to 1 - rho^2.
  if (varying_slope == 1)
    target += log1m(square(rho));
  // Each participant's remaining T - 2 orthonormal contrasts have mean zero.
  target += -J * (T - 2) * log(sigma) - 0.5 * residual_ss / square(sigma);
  for (j in 1:J) {
    vector[2] observation;
    observation[1] = level[j];
    observation[2] = trend[j];
    observation ~ multi_normal_cholesky(mu, L);
  }
}
")
tutorial_model <- stan_model(model_name = "tutorial_reproduction", model_code = "
// Re-expresses Table 3 of Sorensen et al. (2016) in non-centred form.
// Flat priors on beta and positive scales match the original model.
// Normal log(rt) is proportional to the original lognormal(rt) likelihood.
data {
  int<lower=1> N;
  int<lower=1> J;
  int<lower=1> K;
  array[N] int<lower=1, upper=J> subj;
  array[N] int<lower=1, upper=K> item;
  vector[N] log_rt;
  vector[N] contrast;
}
parameters {
  vector[2] beta;
  vector[J] subject_z;
  vector[K] item_z;
  real<lower=0> sigma_e;
  real<lower=0> sigma_u;
  real<lower=0> sigma_w;
}
model {
  subject_z ~ std_normal();
  item_z ~ std_normal();
  log_rt ~ normal(beta[1] + beta[2] * contrast
                  + sigma_u * subject_z[subj] + sigma_w * item_z[item],
                  sigma_e);
}
")

# Identical recorded days for all participants let us reduce each trajectory
# to two orthonormal coordinates and an orthogonal residual sum of squares.
stan_data <- function(dat, varying, scale = 1) {
  trajectories <- split(dat, dat$Subject, drop = TRUE)
  x <- sort(unique(dat$x))
  Y <- vapply(trajectories, function(d) {
    d <- d[order(d$x), ]
    stopifnot(isTRUE(all.equal(as.numeric(d$x), as.numeric(x))))
    d$Reaction
  }, numeric(length(x)))
  xc <- x - mean(x)
  x_norm <- sqrt(sum(xc^2))
  Q <- cbind(rep(1 / sqrt(length(x)), length(x)), xc / x_norm)
  coord <- crossprod(Q, Y)
  residual <- Y - Q %*% coord
  list(stan = list(J = ncol(Y), T = nrow(Y), varying_slope = as.integer(varying),
                   x_bar = mean(x), x_norm = x_norm, level = coord[1, ],
                   trend = coord[2, ], residual_ss = sum(residual^2),
                   prior_scale = scale),
       residual_ss = colSums(residual^2), Y = Y, x = x)
}

fit_stan <- function(compiled, data, seed, kept = 1000L, chain_cores = getOption("mc.cores"),
                     delta = 0.95) {
  sampling(compiled, data = data, seed = seed, chains = 4, cores = chain_cores,
           iter = 2 * kept, warmup = kept, refresh = 0,
           control = list(adapt_delta = delta, max_treedepth = 12))
}

draw_array <- function(fit, variables) {
  posterior::as_draws_array(rstan::extract(fit, pars = variables, permuted = FALSE))
}
summarize <- function(draws) {
  as.data.frame(summarise_draws(draws, mean, median,
    lower = function(x) unname(quantile(x, .025)),
    upper = function(x) unname(quantile(x, .975)), rhat, ess_bulk, ess_tail))
}
diagnose <- function(fit, draws) {
  sampler <- do.call(rbind, get_sampler_params(fit, inc_warmup = FALSE))
  s <- summarize(draws)
  data.frame(max_rhat = max(s$rhat), min_bulk_ess = min(s$ess_bulk),
             min_tail_ess = min(s$ess_tail), divergences = sum(sampler[, "divergent__"]),
             depth_limit = sum(sampler[, "treedepth__"] >= 12))
}
tag <- function(df, label) data.frame(model = label, df, check.names = FALSE)
sleep <- lme4::sleepstudy
sleep$x <- sleep$Days - 2
stopifnot(nrow(sleep) == 180, nlevels(sleep$Subject) == 18)
out(sleep, "sleepstudy_data.csv")

main0 <- stan_data(sleep, FALSE)
main1 <- stan_data(sleep, TRUE)
main_fits <- list(RI = fit_stan(model, main0$stan, 441101),
                  RS = fit_stan(model, main1$stan, 441102))
main_draws <- list(RI = draw_array(main_fits$RI, pars[1:4]),
                   RS = draw_array(main_fits$RS, pars))
main_tables <- Map(function(d, label) tag(summarize(d), label), main_draws, names(main_draws))
out(do.call(rbind, main_tables), "posterior.csv")
out(do.call(rbind, Map(function(f, d, label) tag(diagnose(f, d), label),
                       main_fits, main_draws, names(main_fits))), "diagnostics.csv")
rs <- as_draws_df(main_draws$RS)
out(data.frame(prob_positive_beta = mean(rs$beta > 0),
               probability_new_positive_slope = mean(pnorm(rs$beta / rs$tau1))),
    "probabilities.csv")

# REML matches each Bayesian model's mean and covariance structure.
reml <- list(RI = lmer(Reaction ~ x + (1 | Subject), sleep),
             RS = lmer(Reaction ~ x + (x | Subject), sleep))
reml_table <- function(f, label) {
  vc <- as.matrix(VarCorr(f)$Subject)
  cor <- attr(VarCorr(f)$Subject, "correlation")
  intervals <- confint(f, parm = names(fixef(f)), method = "Wald")
  estimates <- c(unname(fixef(f)), sigma(f), sqrt(vc[1, 1]),
                 if (nrow(vc) == 2) c(sqrt(vc[2, 2]), cor[1, 2]))
  data.frame(model = label, variable = head(pars, length(estimates)), estimate = estimates,
             lower = c(intervals[, 1], rep(NA, length(estimates) - 2)),
             upper = c(intervals[, 2], rep(NA, length(estimates) - 2)))
}
out(do.call(rbind, Map(reml_table, reml, names(reml))), "reml.csv")

# Held-out subject likelihood integrates over its random effects. Each column
# is a complete trajectory. Its Gaussian log density includes all constants.
subject_log_lik <- function(draws, info) {
  d <- as_draws_df(draws)
  if (!"tau1" %in% names(d)) d$tau1 <- d$rho <- 0
  h <- info$stan
  s2 <- d$sigma^2
  cross <- d$rho * d$tau0 * d$tau1
  a <- s2 + h$T * (d$tau0^2 + 2 * h$x_bar * cross + (h$x_bar * d$tau1)^2)
  b <- sqrt(h$T) * h$x_norm * (cross + h$x_bar * d$tau1^2)
  c <- s2 + (h$x_norm * d$tau1)^2
  mu1 <- sqrt(h$T) * (d$alpha + h$x_bar * d$beta)
  mu2 <- h$x_norm * d$beta
  det <- a * c - b^2
  values <- vapply(seq_len(h$J), function(j) {
    u <- h$level[j] - mu1
    v <- h$trend[j] - mu2
    -.5 * (h$T * log(2*pi) + log(det) + (h$T-2) * log(s2) +
           (c*u^2 - 2*b*u*v + a*v^2) / det + info$residual_ss[j] / s2)
  }, numeric(nrow(d)))
  if (h$J == 1) return(as.numeric(values))
  array(values, c(niterations(draws), nchains(draws), h$J))
}
# Verify the projected log densities against dense multivariate calculations.
check_density <- function(draws, info) {
  d <- as_draws_df(draws)[1, ]
  Z <- cbind(1, info$x)
  G <- matrix(c(d$tau0^2, d$rho*d$tau0*d$tau1, d$rho*d$tau0*d$tau1,
                d$tau1^2), 2)
  V <- Z %*% G %*% t(Z) + diag(d$sigma^2, length(info$x))
  e <- info$Y[, 1] - Z %*% c(d$alpha, d$beta)
  dense <- -.5 * (length(info$x)*log(2*pi) + as.numeric(determinant(V, TRUE)$modulus) +
                   drop(crossprod(e, solve(V, e))))
  stopifnot(isTRUE(all.equal(dense, subject_log_lik(draws, info)[1, 1, 1])))
}
check_density(main_draws$RS, main1)

log_liks <- Map(subject_log_lik, main_draws, list(main0, main1))
psis <- lapply(log_liks, function(ll) loo(ll, r_eff = relative_eff(
  exp(sweep(ll, 3, apply(ll, 3, max), "-")))))
waics <- lapply(log_liks, waic)
subjects <- levels(sleep$Subject)
log_mean_exp <- function(x) { m <- max(x); m + log(mean(exp(x - m))) }
scores <- matrix(NA_real_, length(subjects), 2, dimnames = list(subjects, c("RI", "RS")))
cv_checks <- vector("list", length(subjects) * 2)
for (j in seq_along(subjects)) {
  test <- sleep$Subject == subjects[j]
  for (k in 1:2) {
    varying <- k == 2
    train <- stan_data(sleep[!test, ], varying)
    held <- stan_data(sleep[test, ], varying)
    ff <- fit_stan(model, train$stan, 442000 + 10*j + k, kept = 500)
    dd <- draw_array(ff, if (varying) pars else pars[1:4])
    scores[j, k] <- log_mean_exp(subject_log_lik(dd, held))
    cv_checks[[2*(j-1) + k]] <- data.frame(subject = subjects[j], model = colnames(scores)[k],
                                          diagnose(ff, dd))
  }
}
delta <- scores[, "RS"] - scores[, "RI"]
out(data.frame(Subject = subjects, RI = scores[, 1], RS = scores[, 2],
               difference = delta, k_RI = pareto_k_values(psis$RI),
               k_RS = pareto_k_values(psis$RS),
               p_waic_RI = waics$RI$pointwise[, "p_waic"],
               p_waic_RS = waics$RS$pointwise[, "p_waic"]), "loo_subjects.csv")
out(do.call(rbind, cv_checks), "loo_diagnostics.csv")
out(data.frame(model = c("RI", "RS"), exact_elpd_loo = colSums(scores),
               psis_elpd_loo = sapply(psis, function(x) x$estimates["elpd_loo", "Estimate"]),
               waic = sapply(waics, function(x) x$estimates["waic", "Estimate"]),
               max_pareto_k = sapply(psis, function(x) max(pareto_k_values(x))),
               n_waic_flags = sapply(waics, function(x) sum(x$pointwise[, "p_waic"] > .4))),
    "comparison.csv")
out(data.frame(delta_elpd = sum(delta), paired_se = sqrt(length(delta)*var(delta)),
               subjects_favoring_RS = sum(delta > 0)), "loo_difference.csv")

# Predictive checks replicate 18 new trajectories on the same days.
# Compare the SD of the individual OLS slopes and their largest positive value.
sample_trajectories <- function(x, J, alpha, beta, sigma, tau0, tau1, rho) {
  z0 <- rnorm(J)
  z1 <- rnorm(J)
  a <- alpha + tau0*z0
  b <- beta + tau1*(rho*z0 + sqrt(1-rho^2)*z1)
  outer(rep(1, length(x)), a) + outer(x, b) +
    matrix(rnorm(length(x)*J, sd = sigma), nrow = length(x))
}
stats_trajectory <- function(Y, x) {
  xc <- x - mean(x)
  slope <- drop(crossprod(xc, Y)) / sum(xc^2)
  c(slope_sd = sd(slope), max_slope = max(slope), max_rt = max(Y))
}
set.seed(441110)
observed <- stats_trajectory(main1$Y, main1$x)
ppc <- do.call(rbind, lapply(names(main_draws), function(label) {
  d <- as_draws_df(main_draws[[label]])
  if (label == "RI") d$tau1 <- d$rho <- 0
  d <- d[sample.int(nrow(d), 2000), ]
  vals <- vapply(seq_len(nrow(d)), function(i) {
    Y <- sample_trajectories(main1$x, 18, d$alpha[i], d$beta[i], d$sigma[i],
                             d$tau0[i], d$tau1[i], d$rho[i])
    stats_trajectory(Y, main1$x)
  }, numeric(length(observed)))
  data.frame(model = label, t(vals))
}))
out(ppc, "predictive_draws.csv")
out(do.call(rbind, lapply(split(ppc, ppc$model), function(d)
  data.frame(model = d$model[1], statistic = names(observed), observed = observed,
             median = vapply(d[names(observed)], median, numeric(1)),
             lower = vapply(d[names(observed)], quantile, numeric(1), .025),
             upper = vapply(d[names(observed)], quantile, numeric(1), .975),
             tail = colMeans(sweep(as.matrix(d[names(observed)]), 2, observed, ">="))))),
  "predictive_checks.csv")

# Sensitivity to scale priors and to excluding the two adaptation days.
sens <- list(
  narrower = fit_stan(model, stan_data(sleep, TRUE, .5)$stan, 441120),
  wider = fit_stan(model, stan_data(sleep, TRUE, 2)$stan, 441121),
  days_2_to_9 = fit_stan(model, stan_data(subset(sleep, Days >= 2), TRUE)$stan, 441122))
sens_draws <- lapply(sens, draw_array, variables = pars)
out(do.call(rbind, Map(function(d, label) tag(summarize(d), label),
                       sens_draws, names(sens_draws))), "sensitivity.csv")

# Parameter recovery on 24 independent, seeded datasets with the same layout.
truth <- c(alpha = 275, beta = 10, sigma = 25, tau0 = 30, tau1 = 6, rho = .30)
sim_results <- vector("list", 24)
sim_diagnostics <- vector("list", 24)
for (i in seq_along(sim_results)) {
  set.seed(443000+i)
  Y <- do.call(sample_trajectories, c(list(x = main1$x, J = 18), as.list(truth)))
  simulated <- data.frame(Subject = factor(rep(1:18, each = nrow(Y))),
                          x = rep(main1$x, 18), Reaction = as.numeric(Y))
  f <- fit_stan(model, stan_data(simulated, TRUE)$stan, 444000+i, kept = 500)
  d <- draw_array(f, pars)
  s <- summarize(d)
  sim_results[[i]] <- data.frame(run = i, s, truth = truth[s$variable])
  sim_diagnostics[[i]] <- data.frame(run = i, diagnose(f, d))
}
sim <- do.call(rbind, sim_results)
out(sim, "simulation_runs.csv")
out(do.call(rbind, sim_diagnostics), "simulation_diagnostics.csv")
out(do.call(rbind, lapply(split(sim, sim$variable), function(d)
  data.frame(variable = d$variable[1], truth = d$truth[1], bias = mean(d$mean-d$truth),
             rmse = sqrt(mean((d$mean-d$truth)^2)),
             covered = sum(d$lower <= d$truth & d$upper >= d$truth),
             runs = nrow(d), mean_width = mean(d$upper-d$lower)))), "simulation_summary.csv")

# Table 3 in the published tutorial: crossed subject/item random intercepts.
# Gibson and Wu head-noun observations from BayesLMMTutorial.
# https://github.com/vasishth/BayesLMMTutorial
# The MIT License (MIT)
# 
# Copyright (c) 2015 Shravan Vasishth
# 
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
# 
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
# 
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.
# 
reading <- read.table(header = TRUE, text = "
subj item type rt
1 13 obj-ext 1561
1 6 subj-ext 959
1 5 obj-ext 582
1 9 obj-ext 294
1 14 subj-ext 438
1 4 subj-ext 286
1 8 subj-ext 438
1 10 subj-ext 278
1 2 subj-ext 542
1 11 obj-ext 494
1 7 obj-ext 270
1 3 obj-ext 406
1 16 subj-ext 374
1 15 obj-ext 286
1 1 obj-ext 246
11 5 obj-ext 398
11 13 obj-ext 1280
11 6 subj-ext 5006
11 11 obj-ext 373
11 8 subj-ext 813
11 2 subj-ext 603
11 10 subj-ext 574
11 9 obj-ext 349
11 16 subj-ext 382
11 3 obj-ext 366
11 15 obj-ext 362
11 4 subj-ext 430
11 1 obj-ext 286
11 14 subj-ext 270
11 7 obj-ext 302
12 11 subj-ext 686
12 10 obj-ext 626
12 4 obj-ext 1328
12 16 obj-ext 580
12 13 subj-ext 6217
12 8 obj-ext 1019
12 2 obj-ext 714
12 5 subj-ext 1136
12 15 subj-ext 642
12 14 obj-ext 2308
12 3 subj-ext 717
12 6 obj-ext 641
12 1 subj-ext 1361
12 9 subj-ext 552
12 7 subj-ext 742
14 4 obj-ext 976
14 1 subj-ext 582
14 6 obj-ext 334
14 13 subj-ext 1360
14 11 subj-ext 422
14 9 subj-ext 1128
14 15 subj-ext 526
14 2 obj-ext 502
14 7 subj-ext 497
14 5 subj-ext 695
14 16 obj-ext 302
14 14 obj-ext 1015
14 10 obj-ext 350
14 8 obj-ext 1641
14 3 subj-ext 494
15 9 obj-ext 551
15 6 subj-ext 472
15 3 obj-ext 616
15 4 subj-ext 387
15 7 obj-ext 385
15 13 obj-ext 342
15 1 obj-ext 238
15 15 obj-ext 607
15 11 obj-ext 263
15 14 subj-ext 287
15 5 obj-ext 678
15 2 subj-ext 263
15 10 subj-ext 313
15 16 subj-ext 294
15 8 subj-ext 252
16 16 obj-ext 1373
16 2 obj-ext 353
16 13 subj-ext 335
16 15 subj-ext 725
16 5 subj-ext 355
16 8 obj-ext 910
16 4 obj-ext 395
16 1 subj-ext 340
16 9 subj-ext 335
16 14 obj-ext 442
16 11 subj-ext 1072
16 3 subj-ext 350
16 7 subj-ext 300
16 10 obj-ext 433
16 6 obj-ext 270
17 16 subj-ext 597
17 5 obj-ext 635
17 6 subj-ext 420
17 7 obj-ext 483
17 2 subj-ext 391
17 10 subj-ext 676
17 3 obj-ext 878
17 8 subj-ext 424
17 14 subj-ext 337
17 15 obj-ext 494
17 9 obj-ext 531
17 13 obj-ext 897
17 1 obj-ext 417
17 11 obj-ext 383
17 4 subj-ext 345
18 1 subj-ext 302
18 11 subj-ext 318
18 15 subj-ext 510
18 5 subj-ext 4649
18 3 subj-ext 1344
18 8 obj-ext 639
18 14 obj-ext 454
18 10 obj-ext 310
18 6 obj-ext 486
18 4 obj-ext 310
18 9 subj-ext 318
18 16 obj-ext 294
18 2 obj-ext 301
18 13 subj-ext 238
18 7 subj-ext 254
19 7 obj-ext 265
19 13 obj-ext 208
19 10 subj-ext 189
19 9 obj-ext 224
19 5 obj-ext 241
19 2 subj-ext 251
19 16 subj-ext 202
19 3 obj-ext 243
19 11 obj-ext 179
19 1 obj-ext 172
19 6 subj-ext 191
19 4 subj-ext 194
19 8 subj-ext 1652
19 14 subj-ext 196
19 15 obj-ext 199
2 6 obj-ext 414
2 15 subj-ext 847
2 11 subj-ext 230
2 5 subj-ext 390
2 16 obj-ext 550
2 13 subj-ext 342
2 14 obj-ext 373
2 3 subj-ext 254
2 8 obj-ext 582
2 2 obj-ext 278
2 9 subj-ext 389
2 10 obj-ext 262
2 7 subj-ext 318
2 1 subj-ext 286
2 4 obj-ext 734
20 10 obj-ext 1384
20 1 subj-ext 253
20 3 subj-ext 274
20 6 obj-ext 238
20 16 obj-ext 330
20 8 obj-ext 1048
20 4 obj-ext 243
20 14 obj-ext 255
20 5 subj-ext 437
20 7 subj-ext 254
20 15 subj-ext 265
20 11 subj-ext 207
20 13 subj-ext 259
20 2 obj-ext 243
20 9 subj-ext 197
21 9 obj-ext 245
21 7 obj-ext 807
21 11 obj-ext 1112
21 13 obj-ext 334
21 5 obj-ext 319
21 4 subj-ext 823
21 10 subj-ext 302
21 8 subj-ext 253
21 2 subj-ext 246
21 6 subj-ext 221
21 1 obj-ext 262
21 16 subj-ext 301
21 3 obj-ext 246
21 14 subj-ext 288
21 15 obj-ext 253
22 13 subj-ext 4383
22 11 subj-ext 342
22 3 subj-ext 611
22 6 obj-ext 559
22 2 obj-ext 493
22 16 obj-ext 508
22 4 obj-ext 415
22 10 obj-ext 303
22 5 subj-ext 3796
22 7 subj-ext 352
22 14 obj-ext 1483
22 1 subj-ext 594
22 15 subj-ext 291
22 9 subj-ext 702
22 8 obj-ext 340
23 5 obj-ext 807
23 11 obj-ext 639
23 1 obj-ext 374
23 3 obj-ext 446
23 4 subj-ext 1248
23 16 subj-ext 2507
23 15 obj-ext 534
23 9 obj-ext 349
23 8 subj-ext 630
23 2 subj-ext 406
23 10 subj-ext 270
23 6 subj-ext 454
23 13 obj-ext 1079
23 7 obj-ext 366
23 14 subj-ext 213
24 5 subj-ext 741
24 16 obj-ext 306
24 14 obj-ext 349
24 8 obj-ext 987
24 1 subj-ext 670
24 15 subj-ext 444
24 11 subj-ext 513
24 7 subj-ext 309
24 6 obj-ext 572
24 10 obj-ext 706
24 13 subj-ext 3145
24 2 obj-ext 576
24 4 obj-ext 650
24 9 subj-ext 370
24 3 subj-ext 555
26 16 obj-ext 470
26 3 subj-ext 470
26 15 subj-ext 358
26 4 obj-ext 318
26 8 obj-ext 582
26 6 obj-ext 326
26 11 subj-ext 438
26 1 subj-ext 534
26 2 obj-ext 542
26 13 subj-ext 422
26 10 obj-ext 358
26 7 subj-ext 374
26 9 subj-ext 310
26 5 subj-ext 366
26 14 obj-ext 350
27 3 obj-ext 360
27 8 subj-ext 1060
27 16 subj-ext 515
27 9 obj-ext 280
27 1 obj-ext 367
27 15 obj-ext 683
27 13 obj-ext 944
28 11 subj-ext 1096
28 13 subj-ext 1048
28 8 obj-ext 470
28 9 subj-ext 526
28 3 subj-ext 302
28 4 obj-ext 230
28 6 obj-ext 246
28 7 subj-ext 302
28 16 obj-ext 326
28 2 obj-ext 382
28 14 obj-ext 254
28 15 subj-ext 2988
28 10 obj-ext 453
28 5 subj-ext 406
28 1 subj-ext 358
29 3 obj-ext 374
29 5 obj-ext 374
29 11 obj-ext 245
29 1 obj-ext 285
29 8 subj-ext 318
29 13 obj-ext 350
29 6 subj-ext 213
29 7 obj-ext 285
29 10 subj-ext 246
29 16 subj-ext 326
29 15 obj-ext 454
29 2 subj-ext 278
29 9 obj-ext 189
29 4 subj-ext 189
29 14 subj-ext 206
3 10 subj-ext 445
3 14 subj-ext 1136
3 5 obj-ext 312
3 11 obj-ext 303
3 16 subj-ext 322
3 6 subj-ext 291
3 8 subj-ext 454
3 9 obj-ext 352
3 13 obj-ext 314
3 1 obj-ext 313
3 7 obj-ext 269
3 3 obj-ext 349
3 2 subj-ext 283
3 15 obj-ext 1860
3 4 subj-ext 1053
30 2 obj-ext 372
30 11 subj-ext 349
30 6 obj-ext 290
30 10 obj-ext 334
30 15 subj-ext 482
30 5 subj-ext 573
30 16 obj-ext 437
30 3 subj-ext 302
30 13 subj-ext 451
30 7 subj-ext 516
30 8 obj-ext 539
30 9 subj-ext 285
30 1 subj-ext 281
30 14 obj-ext 554
30 4 obj-ext 279
31 16 subj-ext 406
31 10 subj-ext 366
31 6 subj-ext 414
31 15 obj-ext 302
31 2 subj-ext 438
31 7 obj-ext 254
31 11 obj-ext 470
31 1 obj-ext 286
31 14 subj-ext 430
31 3 obj-ext 246
31 8 subj-ext 3285
31 13 obj-ext 286
31 9 obj-ext 278
31 5 obj-ext 374
31 4 subj-ext 214
32 9 subj-ext 369
32 3 subj-ext 361
32 15 subj-ext 240
32 8 obj-ext 252
32 16 obj-ext 345
32 7 subj-ext 220
32 10 obj-ext 333
32 6 obj-ext 244
32 5 subj-ext 250
32 1 subj-ext 299
32 11 subj-ext 230
32 13 subj-ext 324
32 2 obj-ext 275
32 4 obj-ext 200
32 14 obj-ext 263
33 15 obj-ext 767
33 4 subj-ext 237
33 3 obj-ext 254
33 7 obj-ext 221
33 5 obj-ext 214
33 10 subj-ext 799
33 6 subj-ext 270
33 2 subj-ext 221
33 1 obj-ext 205
33 16 subj-ext 707
33 13 obj-ext 294
33 9 obj-ext 309
33 8 subj-ext 302
33 11 obj-ext 254
33 14 subj-ext 246
34 4 obj-ext 287
34 1 subj-ext 369
34 6 obj-ext 367
34 14 obj-ext 331
34 11 subj-ext 343
34 10 obj-ext 379
34 2 obj-ext 726
34 15 subj-ext 322
34 9 subj-ext 292
34 5 subj-ext 478
34 13 subj-ext 298
34 3 subj-ext 366
34 16 obj-ext 257
34 8 obj-ext 435
34 7 subj-ext 270
35 16 subj-ext 318
35 2 subj-ext 366
35 8 subj-ext 294
35 5 obj-ext 534
35 4 subj-ext 245
35 13 obj-ext 1008
35 1 obj-ext 1056
35 14 subj-ext 695
35 7 obj-ext 294
35 3 obj-ext 408
35 11 obj-ext 398
35 10 subj-ext 310
35 9 obj-ext 294
35 6 subj-ext 294
35 15 obj-ext 293
36 2 obj-ext 560
36 11 subj-ext 969
36 15 subj-ext 314
36 5 subj-ext 2366
36 16 obj-ext 399
36 14 obj-ext 515
36 3 subj-ext 332
36 8 obj-ext 1275
36 1 subj-ext 295
36 13 subj-ext 377
36 9 subj-ext 274
36 10 obj-ext 250
36 4 obj-ext 267
36 6 obj-ext 243
36 7 subj-ext 222
37 14 subj-ext 935
37 6 subj-ext 1585
37 8 subj-ext 1280
37 16 subj-ext 2676
37 11 obj-ext 695
37 5 obj-ext 831
37 7 obj-ext 791
37 3 obj-ext 550
37 4 subj-ext 470
37 9 obj-ext 422
37 13 obj-ext 518
37 15 obj-ext 454
37 1 obj-ext 526
37 10 subj-ext 543
37 2 subj-ext 614
38 16 subj-ext 318
38 2 subj-ext 278
38 10 subj-ext 493
38 15 obj-ext 622
38 4 subj-ext 238
38 13 obj-ext 262
38 6 subj-ext 286
38 9 obj-ext 324
38 8 subj-ext 238
38 1 obj-ext 254
38 7 obj-ext 302
38 11 obj-ext 300
38 3 obj-ext 230
38 5 obj-ext 262
38 14 subj-ext 686
39 2 subj-ext 374
39 16 subj-ext 302
39 7 obj-ext 206
39 13 obj-ext 445
39 6 subj-ext 278
39 5 obj-ext 214
39 10 subj-ext 230
39 11 obj-ext 2053
39 9 obj-ext 182
39 15 obj-ext 430
39 14 subj-ext 222
39 1 obj-ext 206
39 3 obj-ext 462
39 4 subj-ext 270
39 8 subj-ext 3814
4 9 subj-ext 310
4 8 obj-ext 1753
4 1 subj-ext 478
4 3 subj-ext 334
4 6 obj-ext 296
4 2 obj-ext 245
4 4 obj-ext 246
4 16 obj-ext 1449
4 11 subj-ext 301
4 10 obj-ext 340
4 7 subj-ext 318
4 5 subj-ext 270
4 13 subj-ext 198
4 14 obj-ext 205
4 15 subj-ext 197
40 4 obj-ext 462
40 1 subj-ext 422
40 3 subj-ext 421
40 15 subj-ext 461
40 9 subj-ext 390
40 16 obj-ext 294
40 8 obj-ext 1509
40 10 obj-ext 358
40 2 obj-ext 318
40 7 subj-ext 356
40 5 subj-ext 1262
40 13 subj-ext 318
40 6 obj-ext 438
40 14 obj-ext 278
40 11 subj-ext 390
5 11 obj-ext 431
5 16 subj-ext 2071
5 4 subj-ext 278
5 1 obj-ext 387
5 5 obj-ext 624
5 14 subj-ext 583
5 15 obj-ext 390
5 13 obj-ext 450
5 8 subj-ext 1421
5 3 obj-ext 1859
5 9 obj-ext 402
5 10 subj-ext 377
5 2 subj-ext 495
5 7 obj-ext 282
5 6 subj-ext 279
6 1 subj-ext 299
6 6 obj-ext 414
6 8 obj-ext 1003
6 7 subj-ext 322
6 9 subj-ext 355
6 16 obj-ext 841
6 4 obj-ext 344
6 3 subj-ext 629
6 11 subj-ext 526
6 15 subj-ext 339
6 13 subj-ext 369
6 5 subj-ext 621
6 2 obj-ext 218
6 10 obj-ext 244
6 14 obj-ext 193
7 2 subj-ext 1609
7 6 subj-ext 647
7 1 obj-ext 374
7 8 subj-ext 679
7 11 obj-ext 342
7 4 subj-ext 318
7 10 subj-ext 326
7 7 obj-ext 254
7 15 obj-ext 334
7 16 subj-ext 960
7 9 obj-ext 430
7 13 obj-ext 286
7 3 obj-ext 309
7 14 subj-ext 438
7 5 obj-ext 270
8 6 obj-ext 282
8 13 subj-ext 729
8 16 obj-ext 522
8 8 obj-ext 1635
8 9 subj-ext 422
8 10 obj-ext 1396
8 5 subj-ext 299
8 2 obj-ext 274
8 11 subj-ext 350
8 7 subj-ext 302
8 3 subj-ext 327
8 14 obj-ext 305
8 4 obj-ext 429
8 1 subj-ext 217
8 15 subj-ext 344
9 10 subj-ext 1376
9 2 subj-ext 903
9 3 obj-ext 390
9 14 subj-ext 358
9 13 obj-ext 382
9 4 subj-ext 398
9 5 obj-ext 342
9 1 obj-ext 334
9 9 obj-ext 470
9 6 subj-ext 374
9 15 obj-ext 406
9 16 subj-ext 342
9 7 obj-ext 478
9 8 subj-ext 510
9 11 obj-ext 350
")
reading_data <- list(N = nrow(reading), J = length(unique(reading$subj)),
                     K = length(unique(reading$item)), subj = as.integer(factor(reading$subj)),
                     item = as.integer(factor(reading$item)), log_rt = log(reading$rt),
                     contrast = ifelse(reading$type == "subj-ext", -1, 1))
stopifnot(reading_data$N == 547, reading_data$J == 37, reading_data$K == 15)
tutorial_fit <- fit_stan(tutorial_model, reading_data, 441130, kept = 1500,
                         delta = .98)
tutorial_draws <- draw_array(tutorial_fit, c("beta", "sigma_e", "sigma_u", "sigma_w"))
reproduced <- summarize(tutorial_draws)
published <- data.frame(variable = c("beta[1]", "beta[2]", "sigma_e", "sigma_u", "sigma_w"),
                        paper_mean = c(6.06, -.04, .52, .26, .20),
                        paper_lower = c(5.92, -.08, .49, .19, .12),
                        paper_upper = c(6.20, .01, .56, .34, .33))
out(merge(published, reproduced, by = "variable", sort = FALSE), "tutorial_reproduction.csv")
out(diagnose(tutorial_fit, tutorial_draws), "tutorial_diagnostics.csv")


# ======================================================================
# PART 2: FIGURES (was STAT4411_figures.R)
# ======================================================================
# Runs after Part 1 has created the CSVs. The trace plot uses the in-memory draws from Part 1.
ink <- "#14293C"
teal <- "#087E80"
amber <- "#A75212"
soft <- "#C8D5DE"
theme_set(theme_minimal(base_size = 12) + theme(
  text = element_text(colour = ink),
  axis.text = element_text(colour = ink),
  axis.title = element_text(face = "bold"),
  panel.grid.minor = element_blank(),
  panel.grid.major = element_line(colour = "#E4ECF0", linewidth = .35),
  plot.margin = margin(5, 9, 5, 5),
  strip.text = element_text(face = "bold", colour = ink),
  legend.position = "top",
  legend.title = element_blank()
))
read_output <- function(name) read.csv(file.path("Analysis_Results", name))
save_plot <- function(plot, name, width, height) {
  ggsave(file.path("Analysis_Results", paste0(name, ".pdf")), plot, width = width, height = height,
         device = grDevices::cairo_pdf, family = "sans", bg = "white")
}

trajectory <- read_output("sleepstudy_data.csv")
day_mean <- aggregate(Reaction ~ Days, trajectory, mean)
p <- ggplot(trajectory, aes(Days, Reaction)) +
  annotate("rect", xmin = -.2, xmax = 1.5, ymin = -Inf, ymax = Inf,
           fill = "#E6EFF3", alpha = .75) +
  geom_line(aes(group = Subject), linewidth = .42, colour = "#7895A5", alpha = .80) +
  geom_point(colour = "#7895A5", size = .75, alpha = .72) +
  geom_line(data = day_mean, colour = teal, linewidth = 1.4) +
  geom_point(data = day_mean, colour = teal, size = 1.9) +
  geom_vline(xintercept = 2, linetype = "dashed", colour = amber, linewidth = .55) +
  scale_x_continuous(breaks = 0:9) +
  labs(x = "Recorded study day", y = "Reaction time (ms)")
save_plot(p, "fig_trajectories", 7.1, 3.45)

trace <- as.data.frame(as_draws_df(main_draws$RS))
trace <- trace[trace$.iteration <= 350, ]
trace_long <- rbind(
  data.frame(trace[c(".iteration", ".chain")], value = trace$beta, parameter = "Population slope (ms/day)"),
  data.frame(trace[c(".iteration", ".chain")], value = trace$tau1, parameter = "Between-subject slope SD (ms/day)")
)
trace_long$parameter <- factor(trace_long$parameter, levels = unique(trace_long$parameter))
p <- ggplot(trace_long, aes(.iteration, value, colour = factor(.chain))) +
  geom_line(linewidth = .34, alpha = .67) +
  facet_wrap(~parameter, scales = "free_y", ncol = 2) +
  scale_colour_manual(values = c(teal, amber, "#5252A0", "#3978B0")) +
  labs(x = "Post-warmup iteration", y = NULL) +
  guides(colour = guide_legend(title = "Chain")) +
  theme(legend.margin = margin(0, 0, 0, 0))
save_plot(p, "fig_trace", 7.1, 2.48)

pred <- read_output("predictive_draws.csv")
obs <- read_output("predictive_checks.csv")
p <- ggplot(pred, aes(slope_sd, fill = model, colour = model)) +
  geom_density(linewidth = .7, alpha = .18) +
  geom_vline(xintercept = obs$observed[obs$statistic == "slope_sd"][1],
             linetype = "dashed", colour = ink, linewidth = .75) +
  scale_colour_manual(values = c(RI = amber, RS = teal)) +
  scale_fill_manual(values = c(RI = amber, RS = teal)) +
  labs(x = "SD of individual OLS slopes (ms/day)", y = "Predictive density")
save_plot(p, "fig_predictive", 6.95, 2.35)

loo <- read_output("loo_subjects.csv")
loo$Subject <- reorder(factor(loo$Subject), loo$difference)
p <- ggplot(loo, aes(Subject, difference, colour = difference > 0)) +
  geom_hline(yintercept = 0, colour = ink, linewidth = .45) +
  geom_segment(aes(xend = Subject, y = 0, yend = difference), linewidth = .72) +
  geom_point(size = 1.85) +
  scale_colour_manual(values = c(amber, teal), guide = "none") +
  labs(x = "Held-out participant", y = "RS minus RI (log score)") +
  theme(axis.text.x = element_text(size = 9), panel.grid.major.x = element_blank())
save_plot(p, "fig_loo", 6.95, 2.35)

simulation <- subset(read_output("simulation_runs.csv"), variable %in% c("beta", "tau1"))
simulation$label <- ifelse(simulation$variable == "beta", "Population slope", "Between-subject slope SD")
simulation$label <- factor(simulation$label, levels = c("Population slope", "Between-subject slope SD"))
targets <- unique(simulation[c("label", "truth")])
simulation$covered <- with(simulation, lower <= truth & upper >= truth)
p <- ggplot(simulation, aes(run, mean, colour = covered)) +
  geom_hline(data = targets, aes(yintercept = truth), linetype = "dashed", linewidth = .55,
             colour = ink) +
  geom_linerange(aes(ymin = lower, ymax = upper), linewidth = .63) +
  geom_point(size = 1.22) +
  facet_wrap(~label, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = c(amber, teal), guide = "none") +
  scale_x_continuous(breaks = seq(4, 24, by = 4)) +
  labs(x = "Simulated dataset", y = "Estimate and 95% CrI (ms/day)")
save_plot(p, "fig_simulation", 7.1, 2.47)

writeLines(capture.output(sessionInfo()), "Analysis_Results/sessionInfo.txt")

# ======================================================================
# PART 3: OPTIONAL GIBBS SAMPLER (was STAT4411_gibbs.R)
# ======================================================================
# Optional conjugate demonstration. Run after or independently of the Stan analysis.
# This model has independent random intercepts and slopes and inverse-gamma
# priors on the variances. It is a different model from the primary Stan RS fit.
suppressPackageStartupMessages({
  library(lme4)
  library(posterior)
})
dir.create("Analysis_Results", showWarnings = FALSE)
dat <- lme4::sleepstudy
dat$x <- dat$Days - 2
groups <- split(dat, dat$Subject)
J <- length(groups)
X <- cbind(1, groups[[1]]$x)
Y <- vapply(groups, function(d) d$Reaction, numeric(nrow(X)))
stopifnot(all(vapply(groups, function(d) identical(d$x, X[, 2]), logical(1))))
XtX <- crossprod(X)
XtY <- crossprod(X, Y)
vars <- c("alpha", "beta", "sigma", "tau0", "tau1")

# IG(a, b) has density proportional to v^(-a-1) exp(-b/v), so
# its inverse is gamma with shape a and rate b.
rgibbs_variance <- function(n, sum_squares, prior_rate, prior_shape = 2) {
  1 / rgamma(1, shape = prior_shape + n/2, rate = prior_rate + sum_squares/2)
}

# For precision P and information vector h, the mean is P^-1 h.
normal_update <- function(P, h) {
  U <- chol(P)
  backsolve(U, forwardsolve(t(U), h)) + backsolve(U, rnorm(nrow(P)))
}

gibbs_chain <- function(seed, warmup = 1000L, kept = 3000L) {
  set.seed(seed)
  fixed_mean <- c(250, 0)
  fixed_precision <- diag(c(100, 20)^-2)
  fixed <- fixed_mean + rnorm(2, sd = c(30, 5))
  tau_sq <- c(900, 36)
  sigma_sq <- 625
  b <- matrix(0, 2, J)
  draws <- matrix(NA_real_, kept, length(vars), dimnames = list(NULL, vars))

  for (i in seq_len(warmup + kept)) {
    person_precision <- XtX/sigma_sq + diag(1/tau_sq)
    for (j in seq_len(J)) {
      h_person <- (XtY[, j] - XtX %*% fixed)/sigma_sq
      b[, j] <- normal_update(person_precision, h_person)
    }

    P_fixed <- fixed_precision + J*XtX/sigma_sq
    h_fixed <- fixed_precision %*% fixed_mean +
      (rowSums(XtY) - XtX %*% rowSums(b))/sigma_sq
    fixed <- normal_update(P_fixed, h_fixed)

    residuals <- Y - X %*% sweep(b, 1, fixed, "+")
    sigma_sq <- rgibbs_variance(length(Y), sum(residuals^2), 625)
    tau_sq[1] <- rgibbs_variance(J, sum(b[1, ]^2), 900)
    tau_sq[2] <- rgibbs_variance(J, sum(b[2, ]^2), 36)
    if (i > warmup) draws[i-warmup, ] <- c(fixed, sqrt(sigma_sq), sqrt(tau_sq))
  }
  draws
}

chains <- lapply(441151:441154, gibbs_chain)
draws <- array(NA_real_, c(nrow(chains[[1]]), length(chains), length(vars)),
               dimnames = list(iteration = NULL, chain = NULL, variable = vars))
for (i in seq_along(chains)) draws[, i, ] <- chains[[i]]
stopifnot(all(is.finite(draws)))
summary <- summarise_draws(as_draws_array(draws), mean,
  lower = function(x) unname(quantile(x, .025)),
  upper = function(x) unname(quantile(x, .975)), rhat, ess_bulk, ess_tail)
write.csv(summary, "Analysis_Results/gibbs_conjugate.csv", row.names = FALSE)
print(summary)

# ======================================================================
# PART 4: REPORT TABLE HELPERS (also embedded in STAT4411_Report.Rmd)
# ======================================================================
result <- function(name) read.csv(file.path("Analysis_Results", paste0(name, ".csv")))
fmt <- function(x, digits = 2) sprintf(paste0("%.", digits, "f"), x)
ci <- function(d, scale = 1) paste0("[", fmt(d$lower * scale), ", ", fmt(d$upper * scale), "]")
estimate <- function(d) paste(fmt(d$mean), ci(d))
post <- result("posterior")
reml <- result("reml")
sens <- result("sensitivity")
sim <- result("simulation_summary")
tut <- result("tutorial_reproduction")
check <- result("predictive_checks")
cv <- result("loo_difference")
subjects <- result("loo_subjects")
pick <- function(d, model, variable) {
  d[d$model == model & d$variable == variable, , drop = FALSE]
}
b <- pick(post, "RS", "beta")
t <- pick(post, "RS", "tau1")
r <- pick(reml, "RS", "beta")
pp <- function(model, stat) check[check$model == model & check$statistic == stat, ]
mx <- pp("RS", "max_rt")
gibbs <- result("gibbs_conjugate")
g <- subset(gibbs, variable == "beta")
gain <- subjects[which.max(subjects$difference), ]
loss <- subjects[which.min(subjects$difference), ]
contrast <- subset(tut, variable == "beta[2]")
values <- c(BetaMean=fmt(b$mean), BetaCI=ci(b), TauMean=fmt(t$mean), TauCI=ci(t),
  DeltaCV=fmt(cv$delta_elpd), DeltaSE=fmt(cv$paired_se), CVWins=cv$subjects_favoring_RS,
  RhoCI=ci(pick(post,"RS","rho")), RemlSlope=fmt(r$estimate), RemlCI=ci(r),
  ChangeMean=fmt(7*b$mean), ChangeCI=ci(b,7), TutRhat=fmt(result("tutorial_diagnostics")$max_rhat,3),
  TutBeta=fmt(contrast$mean), TutCI=ci(contrast), ObservedSD=fmt(pp("RS","slope_sd")$observed),
  PpcRI=ci(pp("RI","slope_sd")), PpcRS=ci(pp("RS","slope_sd")),
  SimBetaCover=sim$covered[sim$variable=="beta"], SimTauCover=sim$covered[sim$variable=="tau1"],
  PostSlope=fmt(pick(sens,"days_2_to_9","beta")$mean), MaxObs=fmt(mx$observed), MaxTail=fmt(mx$tail),
  GibbsMean=fmt(g$mean), GibbsRhat=fmt(max(gibbs$rhat),3), GibbsEss=fmt(min(gibbs$ess_bulk),0),
  RemlRho=fmt(pick(reml,"RS","rho")$estimate), GibbsCI=ci(g), StrongSubject=gain$Subject, StrongGain=fmt(gain$difference),
  WeakSubject=loss$Subject, WeakGain=fmt(loss$difference))
labels <- c(alpha="Baseline mean $\\alpha$", beta="Population slope $\\beta$", sigma="Residual SD $\\sigma$",
            tau0="Baseline SD $\\tau_0$", tau1="Slope SD $\\tau_1$", rho="Correlation $\\rho$")
row_text <- function(...) paste(paste(..., sep=" & "), "\\\\", collapse="\n")
param_rows <- function(fun) paste(vapply(names(labels), fun, character(1)), collapse="\n")
posterior_rows <- param_rows(function(v) {
  ri <- pick(post,"RI",v)
  row_text(labels[[v]], if (nrow(ri)) estimate(ri) else "\\textemdash",
           estimate(pick(post,"RS",v)), fmt(pick(reml,"RS",v)$estimate))
})
simulation_rows <- param_rows(function(v) {
  d <- sim[sim$variable == v, ]
  row_text(labels[[v]],fmt(d$truth),fmt(d$bias),fmt(d$rmse),d$covered,fmt(d$mean_width))
})
d <- result("diagnostics")
cvs <- result("comparison")
tut <- tut[match(c("beta[1]","beta[2]","sigma_e","sigma_u","sigma_w"),tut$variable), ]
tlabels <- c("Grand mean $\\beta_0$","Contrast coefficient $\\beta_1$","Residual SD $\\sigma_e$",
             "Subject SD $\\sigma_u$","Item SD $\\sigma_w$")
scenarios <- c("RS","narrower","wider","days_2_to_9")
slabels <- c("Days 0--9, original priors","Days 0--9, half scales","Days 0--9, double scales","Days 2--9, original priors")
scenario_rows <- vapply(seq_along(scenarios), function(i) {
  data <- if (i == 1) post else sens
  row_text(slabels[i],estimate(pick(data,scenarios[i],"beta")),estimate(pick(data,scenarios[i],"tau1")))
}, character(1))
tables <- c(PosteriorRows=posterior_rows, SimRows=simulation_rows,
  DiagnosticRows=row_text(d$model,fmt(d$max_rhat,3),fmt(d$min_bulk_ess,0),fmt(d$min_tail_ess,0),d$divergences,d$depth_limit),
  LooRows=row_text(cvs$model,fmt(cvs$exact_elpd_loo),fmt(cvs$psis_elpd_loo),fmt(cvs$waic),fmt(cvs$max_pareto_k),cvs$n_waic_flags),
  TutorialRows=row_text(tlabels, paste0(fmt(tut$paper_mean)," [",fmt(tut$paper_lower),", ",fmt(tut$paper_upper),"]"),estimate(tut)),
  SensitivityRows=paste(scenario_rows,collapse="\n"))
