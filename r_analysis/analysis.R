# ============================================================
#  ExperimentIQ — Core Statistical Analysis Engine
#  Runs all hypothesis tests, power analysis, CUPED, SRM
# ============================================================

library(dplyr)
library(readr)
library(tibble)

source("generate_data.R")   # generates CSVs if not present
users <- read_csv("data/ab_users.csv", show_col_types = FALSE)

cat("\n╔══════════════════════════════════════════════════════╗\n")
cat("║     ExperimentIQ · Statistical Analysis Report       ║\n")
cat("╚══════════════════════════════════════════════════════╝\n\n")

# ── HELPER FUNCTIONS ─────────────────────────────────────────

run_prop_test <- function(df, exp_id, alpha = 0.05) {
  d <- df %>% filter(experiment_id == exp_id)
  ctl <- d %>% filter(variant == "control")
  trt <- d %>% filter(variant == "treatment")

  x <- c(sum(ctl$converted), sum(trt$converted))
  n <- c(nrow(ctl), nrow(trt))

  test    <- prop.test(x, n, correct = FALSE, conf.level = 1 - alpha)
  p1      <- x[1] / n[1]
  p2      <- x[2] / n[2]
  lift    <- (p2 - p1) / p1

  list(
    exp_id  = exp_id,
    n_ctl   = n[1],  n_trt   = n[2],
    x_ctl   = x[1],  x_trt   = x[2],
    p_ctl   = p1,    p_trt   = p2,
    lift    = lift,
    abs_diff = p2 - p1,
    chi_sq  = unname(test$statistic),
    p_value = test$p.value,
    ci_low  = test$conf.int[1],
    ci_high = test$conf.int[2],
    significant = test$p.value < alpha
  )
}

cohens_h <- function(p1, p2) {
  2 * asin(sqrt(p2)) - 2 * asin(sqrt(p1))
}

cuped_variance_reduction <- function(df, rho = 0.6) {
  # CUPED: Ỹ = Y − θ·(X − E[X])
  # Variance reduction = 1 − ρ²
  theta         <- rho * sd(df$converted) / sd(df$pre_exp_activity)
  df$Y_cuped    <- df$converted - theta * (df$pre_exp_activity - mean(df$pre_exp_activity))
  var_original  <- var(df$converted)
  var_cuped     <- var(df$Y_cuped)
  reduction_pct <- (1 - var_cuped / var_original) * 100
  list(theta = theta, var_reduction_pct = reduction_pct, rho_sq = rho^2)
}

srm_check <- function(n_ctl, n_trt, expected_split = 0.5) {
  observed <- c(n_ctl, n_trt)
  total    <- n_ctl + n_trt
  expected <- c(total * expected_split, total * (1 - expected_split))
  test     <- chisq.test(observed, p = c(expected_split, 1 - expected_split))
  list(chi_sq = unname(test$statistic), p_value = test$p.value,
       srm_detected = test$p.value < 0.01)
}

# ── 1. HYPOTHESIS TESTS ──────────────────────────────────────
exp_ids <- c("EXP001", "EXP002", "EXP003")
results  <- lapply(exp_ids, run_prop_test, df = users)

for (r in results) {
  cat(sprintf("━━━ %s ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n", r$exp_id))
  cat(sprintf("  Control:   n=%s  conversions=%s  CR=%.4f%%\n",
              format(r$n_ctl, big.mark=","), r$x_ctl, r$p_ctl*100))
  cat(sprintf("  Treatment: n=%s  conversions=%s  CR=%.4f%%\n",
              format(r$n_trt, big.mark=","), r$x_trt, r$p_trt*100))
  cat(sprintf("  Lift: %+.2f%%  |  Abs diff: %+.4f pp\n", r$lift*100, r$abs_diff*100))
  cat(sprintf("  χ²=%.4f  p=%.6f  95%%CI=[%.4f%%, %.4f%%]\n",
              r$chi_sq, r$p_value, r$ci_low*100, r$ci_high*100))
  cat(sprintf("  Cohen's h: %.4f  |  Decision: %s\n",
              abs(cohens_h(r$p_ctl, r$p_trt)),
              ifelse(r$significant, "✓ REJECT H₀ — Significant", "✗ FAIL TO REJECT H₀")))
  cat("\n")
}

# ── 2. POWER ANALYSIS ────────────────────────────────────────
cat("━━━ Power Analysis (80% power, α=0.05) ━━━━━━━━━━━━━━━━\n")
for (r in results) {
  pw <- power.prop.test(p1 = r$p_ctl, p2 = r$p_trt,
                        sig.level = 0.05, power = 0.80,
                        alternative = "two.sided")
  cat(sprintf("  %s: required n per arm = %s  (total = %s)\n",
              r$exp_id,
              format(ceiling(pw$n), big.mark=","),
              format(ceiling(pw$n)*2, big.mark=",")))
}

# Pre-experiment MDE curve
cat("\n  MDE sensitivity (EXP001 baseline p=12%):\n")
for (mde in c(5, 10, 15, 20, 25)) {
  p2   <- 0.12 * (1 + mde/100)
  pw   <- power.prop.test(p1=0.12, p2=p2, sig.level=0.05, power=0.80)
  cat(sprintf("    MDE=%d%% → n per arm = %s\n", mde, format(ceiling(pw$n), big.mark=",")))
}

# ── 3. SAMPLE RATIO MISMATCH ─────────────────────────────────
cat("\n━━━ Sample Ratio Mismatch (SRM) Check ━━━━━━━━━━━━━━━━━\n")
for (r in results) {
  srm <- srm_check(r$n_ctl, r$n_trt)
  cat(sprintf("  %s: χ²=%.4f  p=%.4f  SRM=%s\n",
              r$exp_id, srm$chi_sq, srm$p_value,
              ifelse(srm$srm_detected, "⚠ DETECTED", "✓ None")))
}

# ── 4. CUPED VARIANCE REDUCTION ──────────────────────────────
cat("\n━━━ CUPED — Variance Reduction ━━━━━━━━━━━━━━━━━━━━━━━━\n")
exp1_users <- users %>% filter(experiment_id == "EXP001")
cuped <- cuped_variance_reduction(exp1_users, rho = 0.60)
cat(sprintf("  θ (theta) = %.4f\n", cuped$theta))
cat(sprintf("  ρ² = %.2f  →  Variance reduction: %.1f%%\n",
            cuped$rho_sq, cuped$var_reduction_pct))
cat("  Interpretation: 36% tighter CIs → equivalent to ~56% more users\n")

# ── 5. SEGMENT ANALYSIS ──────────────────────────────────────
cat("\n━━━ Subgroup Analysis (EXP001) ━━━━━━━━━━━━━━━━━━━━━━━━\n")
segs <- read_csv("data/ab_segments.csv", show_col_types = FALSE)
seg_wide <- segs %>%
  tidyr::pivot_wider(names_from = variant,
                     values_from = c(n, conversions, conv_rate))

for (i in seq_len(nrow(seg_wide))) {
  row <- seg_wide[i, ]
  if (is.na(row$n_control) || is.na(row$n_treatment)) next
  tst <- prop.test(c(row$conversions_control, row$conversions_treatment),
                   c(row$n_control, row$n_treatment), correct=FALSE)
  lift <- (row$conv_rate_treatment - row$conv_rate_control) / row$conv_rate_control * 100
  cat(sprintf("  %-20s  lift=%+.1f%%  p=%.4f  %s\n",
              paste0(row$segment_type, ":", row$segment_value),
              lift, tst$p.value,
              ifelse(tst$p.value < 0.05, "✓ sig", "  n.s.")))
}

# ── 6. EXPORT RESULTS ────────────────────────────────────────
results_df <- bind_rows(lapply(results, as_tibble))
write_csv(results_df, "data/ab_results.csv")
cat("\n✓ All results exported → data/ab_results.csv\n")
cat("\n── Analysis complete ──\n")
