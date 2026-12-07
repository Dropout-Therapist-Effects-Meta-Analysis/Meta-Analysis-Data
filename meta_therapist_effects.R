# ---
# META-ANALYSIS OF THERAPIST-LEVEL ICCs FOR DROPOUT 

#
# Input: hf_meta_analysis_data.xlsx, sheet "analysis_data"
# Effect size: yi = logit(ICC) = ln(therapist variance) - ln(pi^2/3)
# Sampling variance: vi = Var(ln variance), from the tier recorded in vi_tier
# ---

# Packages and settings ------------------------------------------------

library(readxl)
library(metafor)
library(dplyr)

data_file          <- "dropout_therapist_effects_meta_analysis_data.xlsx"
target             <- "therapist"  # "therapist" = therapist variance only; "total" = therapist + site variance
rho_samp           <- 0.5          # assumed sampling correlation, Sayer 2022 CPT vs PE
tier5_inflate      <- 1            # multiplier for tier 5 standard errors
L1                 <- pi^2 / 3     # level-1 variance on the logit scale (3.29)
include_candidates <- TRUE         # TRUE keeps Germer 2022

# 1. Load data and derive effect sizes ------------------------------------

raw <- read_excel(data_file, sheet = "analysis_data", na = c("", "NA"))

text_cols <- c("slab", "study", "year", "estimate_label", "cluster_id", "samp_id",
               "site_handling", "est_method", "vi_tier",
               "quality", "design_os", "intervention", "problem", "service_type", "dropout_def")
num_cols  <- setdiff(names(raw), text_cols)

raw <- raw %>%
  mutate(across(all_of(num_cols), ~ suppressWarnings(as.numeric(.x))),
         across(all_of(text_cols), as.character))

# Columns the workbook computes with formulas. They are recomputed here from the
# entered values, then compared with the workbook as a check.
computed_cols <- c("var_th", "var_l3", "k_mean", "se_ln_t5", "se_ln_th", "calib_ratio",
                   "se_var_th", "se_var_l3", "var_total", "se_ln_total",
                   "yi_th", "vi_th", "icc_th", "yi_tot", "vi_tot", "icc_tot")
sheet_vals <- raw[, computed_cols]

convert <- function(d, tier5_inflate = 1) {
  nz <- function(x) ifelse(is.na(x), 0, x)
  z2 <- 2 * qnorm(0.975)
  d %>%
    select(-any_of(computed_cols)) %>%
    mutate(
      # Therapist variance: reported variance > reported SD^2 > back-calculated from the ICC
      var_th = case_when(
        !is.na(var_th_rep)       ~ var_th_rep,
        !is.na(sd_th_rep)        ~ sd_th_rep^2,
        !is.na(icc_for_backcalc) ~ L1 * icc_for_backcalc / (1 - icc_for_backcalc - nz(icc_l3_rep)),
        TRUE                     ~ NA_real_),
      # Site (level-3) variance; 0 for 2-level models
      var_l3 = case_when(
        !is.na(var_l3_rep) ~ var_l3_rep,
        !is.na(sd_l3_rep)  ~ sd_l3_rep^2,
        !is.na(icc_l3_rep) ~ L1 * icc_l3_rep / (1 - icc_for_backcalc - icc_l3_rep),
        TRUE               ~ 0),
      k_mean = n_patients / n_therapists,
      # Tier 5 approximation of SE(ln variance)
      se_ln_t5 = sqrt(2 / n_therapists) *
        (var_th + 1 / (k_mean * p_dropout * (1 - p_dropout))) / var_th,
      # SE(ln variance) by tier
      se_ln_th = case_when(
        vi_tier == "1"  ~ var_th_se_rep / var_th,
        vi_tier == "1b" ~ rel_se_borrowed,
        vi_tier == "2v" ~ (log(var_th_ci_hi) - log(var_th_ci_lo)) / z2,
        vi_tier == "2i" ~ (qlogis(icc_ci_hi) - qlogis(icc_ci_lo)) / z2,
        vi_tier == "3"  ~ 2 * sd_th_se_rep / sd_th_rep,
        vi_tier == "4"  ~ 1 / qnorm(1 - wald_p / 2),
        vi_tier == "5"  ~ tier5_inflate * se_ln_t5,
        TRUE            ~ NA_real_),
      calib_ratio = ifelse(calib == 1, se_ln_th / se_ln_t5, NA_real_),
      se_var_th   = se_ln_th * var_th,
      se_var_l3 = case_when(
        var_l3 == 0           ~ 0,
        !is.na(var_l3_se_rep) ~ var_l3_se_rep,
        !is.na(sd_l3_se_rep)  ~ 2 * sd_l3_rep * sd_l3_se_rep,
        TRUE ~ sqrt(2 / n_l3) *
          (var_l3 + 1 / ((n_patients / n_l3) * p_dropout * (1 - p_dropout)))),
      var_total   = var_th + var_l3,
      se_ln_total = sqrt(se_var_th^2 + se_var_l3^2) / var_total,  # zero covariance assumed
      yi_th  = log(var_th) - log(L1),
      vi_th  = se_ln_th^2,
      icc_th = var_th / (var_th + L1),
      yi_tot  = log(var_total) - log(L1),
      vi_tot  = se_ln_total^2,
      icc_tot = var_total / (var_total + L1)
    )
}

dat <- convert(raw, tier5_inflate)

# Check against the workbook's formula columns (for when tier5_inflate = 1)
if (tier5_inflate == 1) {
  chk  <- c("var_th", "var_l3", "se_ln_th", "yi_th", "vi_th", "yi_tot", "vi_tot")
  difs <- sapply(chk, function(v) suppressWarnings(max(abs(dat[[v]] - sheet_vals[[v]]), na.rm = TRUE)))
  print(round(difs, 10))
  if (any(!is.finite(difs) | difs > 1e-8))
    warning("R values differ from the workbook formulas (or the workbook has no cached values). Inspect before continuing.")
}

# Conversion table
conv_table <- dat %>%
  transmute(slab, estimate_label, vi_tier, var_th, var_l3,
            icc_reported_in_paper, icc_th, icc_tot, se_ln_th, se_ln_total)
print(as.data.frame(conv_table), digits = 3)


# 2. Helper functions -----------------------------------------------------

# Select an estimate set and attach yi / vi for the chosen target
make_set <- function(d, set_col, target, candidates = TRUE) {
  d <- d[!is.na(d[[set_col]]) & d[[set_col]] == 1, ]
  if (!candidates)  d <- d[d$candidate != 1, ]
  d$yi <- if (target == "therapist") d$yi_th else d$yi_tot
  d$vi <- if (target == "therapist") d$vi_th else d$vi_tot
  as.data.frame(d[order(d$est_id), ])
}

# Sampling variance-covariance matrix: estimates sharing a samp_id are correlated
make_V <- function(d, rho) {
  V <- diag(d$vi, nrow = nrow(d))
  for (i in seq_len(nrow(d))) for (j in seq_len(nrow(d))) {
    if (i != j && d$samp_id[i] == d$samp_id[j]) V[i, j] <- rho * sqrt(d$vi[i] * d$vi[j])
  }
  V
}

# Multilevel random-effects model: estimates nested in dataset clusters
fit_mv <- function(d, mods = NULL, rho = rho_samp) {
  V <- make_V(d, rho)
  if (is.null(mods)) {
    rma.mv(yi, V, random = ~ 1 | cluster_id/est_id, data = d,
           method = "REML", test = "t", slab = d$slab)
  } else {
    rma.mv(yi, V, mods = mods, random = ~ 1 | cluster_id/est_id, data = d,
           method = "REML", test = "t", slab = d$slab)
  }
}

# I-squared for rma.mv (share of total variance that is not sampling error), by level
i2_mv <- function(res) {
  W <- solve(res$V)
  X <- model.matrix(res)
  P <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
  100 * res$sigma2 / (sum(res$sigma2) + (res$k - res$p) / sum(diag(P)))
}

# One-row summary on the ICC scale
summ <- function(res, label) {
  p <- predict(res, transf = transf.ilogit)
  pil <- if (!is.null(p$pi.lb)) p$pi.lb else p$cr.lb
  piu <- if (!is.null(p$pi.ub)) p$pi.ub else p$cr.ub
  data.frame(analysis = label, k = res$k, icc = p$pred, ci.lb = p$ci.lb, ci.ub = p$ci.ub,
             pi.lb = pil, pi.ub = piu, row.names = NULL)
}

# Moderator model; rhs is the right-hand side as text, e.g. "factor(site_handling)"
run_mod <- function(d, rhs) {
  vars <- all.vars(as.formula(paste("~", rhs)))
  keep <- complete.cases(d[, vars, drop = FALSE]) &
    rowSums(d[, vars, drop = FALSE] == "NR", na.rm = TRUE) == 0
  d <- d[keep, ]
  cat("\n--- MODERATOR:", rhs, " (k =", nrow(d), ") ---\n")
  if (length(unique(d[[vars[1]]])) < 2) { cat("Only one level; skipped.\n"); return(invisible(NULL)) }
  if (!is.numeric(d[[vars[1]]])) print(table(d[[vars[1]]]))
  res <- tryCatch(fit_mv(d, mods = as.formula(paste("~", rhs))),
                  error = function(e) { cat("Model failed:", conditionMessage(e), "\n"); NULL })
  if (!is.null(res)) print(res)
  invisible(res)
}


# 3. Primary model --------------------------------------------------------

set_col <- if (target == "therapist") "set_primary" else "set_total"
dat_a   <- make_set(dat, set_col, target, candidates = include_candidates)
print(as.data.frame(dat_a[, c("slab", "cluster_id", "vi_tier", "yi", "vi")]), digits = 3)

res <- fit_mv(dat_a)
print(res)

# Pooled ICC with confidence and prediction intervals
print(predict(res, transf = transf.ilogit, digits = 3))

# Cluster-robust inference (uses clubSandwich if installed)
res_rob <- tryCatch(
  robust(res, cluster = dat_a$cluster_id, clubSandwich = TRUE),
  error = function(e) robust(res, cluster = dat_a$cluster_id))
print(res_rob)
print(predict(res_rob, transf = transf.ilogit, digits = 3))

# Heterogeneity: variance components, I-squared by level, profile plots
print(confint(res))
cat("I2 by level (cluster, estimate):", round(i2_mv(res), 1), " total:", round(sum(i2_mv(res)), 1), "\n")
profile(res)   # each curve should peak at its estimate; a flat curve means the component is not identified

# Pooled therapist variance and median odds ratio
var_pooled <- exp(as.numeric(coef(res)) + log(L1))
cat("Pooled variance:", round(var_pooled, 3),
    " Median odds ratio:", round(exp(sqrt(2 * var_pooled) * qnorm(0.75)), 2), "\n")

# Expected dropout rates for therapists at the 10th and 90th percentiles,
# given the dropout rate of a therapist at the median (base_rate)
base_rate <- 0.29
cat("10th / 90th percentile therapist dropout rate:",
    round(plogis(qlogis(base_rate) + qnorm(c(0.10, 0.90)) * sqrt(var_pooled)), 3), "\n")


# 4. Forest plot (sorted by effect size) ----------------------------------

dat_sorted <- dat_a[order(dat_a$yi), ]
res_sorted <- fit_mv(dat_sorted)

forest(res_sorted,
       transf  = transf.ilogit,
       refline = NA,
       header  = c("Study", "ICC [95% CI]"),
       digits  = 3,
       cex     = 0.8,
       xlab    = "Intraclass correlation (latent logit scale)",
       mlab    = "Pooled estimate (multilevel random-effects model)")


# 5. Moderator analyses ---------------------------------------------------
# Read the "Test of Moderators" line; the printed table shows the counts.

run_mod(dat_a, "factor(site_handling)")   # replaces the 2- vs 3-level test
run_mod(dat_a, "factor(model_levels)")
run_mod(dat_a, "factor(adjusted)")
run_mod(dat_a, "factor(vi_tier == '5')")  # approximated vs reported precision
run_mod(dat_a, "factor(intervention)")
run_mod(dat_a, "factor(problem)")
run_mod(dat_a, "factor(service_type)")
run_mod(dat_a, "factor(design_os)")
run_mod(dat_a, "factor(dropout_def)")     # attendance / session threshold / recorded status
run_mod(dat_a, "log(k_mean)")             # mean patients per therapist
run_mod(dat_a, "p_dropout")               # dropout rate


# 6. Sensitivity analyses -------------------------------------------------

run_set <- function(label, set_col, target, candidates = include_candidates,
                    rho = rho_samp, inflate = tier5_inflate) {
  d <- make_set(convert(raw, inflate), set_col, target, candidates)
  summ(fit_mv(d, rho = rho), label)
}

calib_median <- median(dat$calib_ratio, na.rm = TRUE)

sens <- rbind(
  summ(res, "Primary"),
  summ(res_rob, "Primary, cluster-robust"),
  run_set("Other target (therapist vs total)",
          if (target == "therapist") "set_total" else "set_primary",
          if (target == "therapist") "total" else "therapist"),
  run_set("Adjusted estimates preferred", "set_adjpref", "therapist"),
  run_set(if (include_candidates) "Germer 2022 excluded" else "Germer 2022 included",
          set_col, target, candidates = !include_candidates),
  run_set("rho = 0.3", set_col, target, rho = 0.3),
  run_set("rho = 0.8", set_col, target, rho = 0.8),
  run_set(paste0("Tier 5 SEs x ", round(calib_median, 2)), set_col, target, inflate = calib_median)
)

# Two-level model ignoring dependence (also used for the diagnostics below)
res_uni <- rma(yi, vi, data = dat_a, method = "REML", test = "knha", slab = slab)
sens <- rbind(sens, summ(res_uni, "Independent estimates (rma, REML, Knapp-Hartung)"))
print(sens, digits = 3)

# Raw ICC scale (no transformation), delta-method variance
dat_raw    <- dat_a
icc_a      <- plogis(dat_a$yi)
dat_raw$vi <- (icc_a * (1 - icc_a))^2 * dat_a$vi
dat_raw$yi <- icc_a
res_raw    <- fit_mv(dat_raw)
print(res_raw)

# Leave one estimate out
l1o <- do.call(rbind, lapply(seq_len(nrow(dat_a)), function(i) {
  r <- fit_mv(dat_a[-i, ])
  data.frame(omitted = dat_a$slab[i], icc = plogis(as.numeric(coef(r))),
             ci.lb = plogis(r$ci.lb), ci.ub = plogis(r$ci.ub))
}))
print(l1o, digits = 3)

# Leave one cluster out
l1c <- do.call(rbind, lapply(unique(dat_a$cluster_id), function(cl) {
  r <- fit_mv(dat_a[dat_a$cluster_id != cl, ])
  data.frame(omitted = cl, icc = plogis(as.numeric(coef(r))),
             ci.lb = plogis(r$ci.lb), ci.ub = plogis(r$ci.ub))
}))
print(l1c, digits = 3)

plot(l1o$icc, pch = 19, xaxt = "n", xlab = "", ylab = "Pooled ICC if estimate is removed",
     main = "Leave-one-out")
axis(1, at = seq_len(nrow(l1o)), labels = l1o$omitted, las = 2, cex.axis = 0.6)
abline(h = plogis(as.numeric(coef(res))), col = "red", lty = 2)


# 7. Influence and small-study effects ------------------------------------
# baujat(), influence(), regtest(), ranktest() and trimfill() need an rma.uni
# object, so they use res_uni, which treats the estimates as independent.

plot(cooks.distance(res), type = "o", pch = 19, xaxt = "n", xlab = "", ylab = "Cook's distance",
     main = "Influence (multilevel model)")
axis(1, at = seq_len(nrow(dat_a)), labels = dat_a$slab, las = 2, cex.axis = 0.6)

baujat(res_uni)
inf <- influence(res_uni)
print(inf)
plot(inf)

funnel(res, xlab = "logit(ICC)")
title("Funnel plot")

# Egger-type test within the multilevel model (slope on the standard error)
print(fit_mv(dat_a, mods = ~ sqrt(vi)))

print(regtest(res_uni))
print(ranktest(res_uni))
res_tf <- trimfill(res_uni)
print(res_tf)
funnel(res_tf, xlab = "logit(ICC)")


# 8. Tier 5 calibration ---------------------------------------------------

print(as.data.frame(dat[dat$calib == 1,
                        c("slab", "vi_tier", "se_ln_th", "se_ln_t5", "calib_ratio")]), digits = 3)
cat("Median ratio (reported SE / tier 5 SE):", round(calib_median, 3), "\n")

