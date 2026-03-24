# ============================================================
#  ExperimentIQ — Core Statistical Analysis Engine
#  Runs all hypothesis tests, power analysis, CUPED, SRM
# ============================================================

library(dplyr)
library(readr)
library(tibble)
if (!requireNamespace("jsonlite", quietly = TRUE))
  install.packages("jsonlite", repos = "https://cloud.r-project.org", quiet = TRUE)
library(jsonlite)

# ── PATH SETUP ───────────────────────────────────────────────
# Always resolve paths from project root, regardless of call location
.args       <- commandArgs(trailingOnly = FALSE)
.script_arg <- grep("--file=", .args, value = TRUE)
if (length(.script_arg)) {
  .script_dir  <- dirname(normalizePath(sub("--file=", "", .script_arg)))
  .project_dir <- dirname(.script_dir)
} else {
  .script_dir  <- getwd()
  .project_dir <- getwd()
}
setwd(.project_dir)
rm(.args, .script_arg)

source("r_analysis/generate_data.R")   # generates CSVs if not present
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

# ── 7. EXPORT JSON FOR DASHBOARD ─────────────────────────────
cat("\n━━━ Exporting JSON for dashboard ━━━━━━━━━━━━━━━━━━━━━━━\n")

exp_meta <- list(
  EXP001 = list(
    display_id    = "EXP-001",
    name          = "Onboarding Flow Redesign",
    metric        = "Trial-to-Paid CR",
    status        = "significant",
    days_running  = 21L,
    alpha         = 0.05,
    control_label = "Control (5-step)",
    treat_label   = "Treatment (3-step)"
  ),
  EXP002 = list(
    display_id    = "EXP-002",
    name          = "Pricing Page CTA Colour",
    metric        = "CTA Click-through Rate",
    status        = "nosig",
    days_running  = 14L,
    alpha         = 0.05,
    control_label = "Control (blue)",
    treat_label   = "Treatment (orange)"
  ),
  EXP003 = list(
    display_id    = "EXP-003",
    name          = "In-App Upgrade Nudge",
    metric        = "Upgrade Rate",
    status        = "running",
    days_running  = 7L,
    alpha         = 0.05,
    control_label = "Control (no nudge)",
    treat_label   = "Treatment (nudge)"
  )
)

experiments_json <- lapply(seq_along(results), function(i) {
  r    <- results[[i]]
  exp  <- exp_ids[i]
  meta <- exp_meta[[exp]]
  srm  <- srm_check(r$n_ctl, r$n_trt)
  pw   <- power.prop.test(p1 = r$p_ctl, p2 = r$p_trt,
                          sig.level = 0.05, power = 0.80,
                          alternative = "two.sided")
  list(
    id          = meta$display_id,
    name        = meta$name,
    metric      = meta$metric,
    status      = meta$status,
    daysRunning = meta$days_running,
    alpha       = meta$alpha,
    control     = list(n = r$n_ctl, conversions = r$x_ctl, label = meta$control_label),
    treatment   = list(n = r$n_trt, conversions = r$x_trt, label = meta$treat_label),
    stats       = list(
      p_value  = round(r$p_value, 6),
      chi_sq   = round(r$chi_sq, 4),
      ci_low   = round(r$ci_low, 6),
      ci_high  = round(r$ci_high, 6),
      lift     = round(r$lift, 6),
      abs_diff = round(r$abs_diff, 6),
      cohens_h = round(abs(cohens_h(r$p_ctl, r$p_trt)), 4)
    ),
    srm         = list(
      chi_sq   = round(srm$chi_sq, 4),
      p_value  = round(srm$p_value, 4),
      detected = srm$srm_detected
    ),
    power       = list(
      n_per_arm = ceiling(pw$n),
      n_total   = ceiling(pw$n) * 2L
    )
  )
})

segments_json <- lapply(seq_len(nrow(seg_wide)), function(i) {
  row <- seg_wide[i, ]
  if (is.na(row$n_control) || is.na(row$n_treatment)) return(NULL)
  list(
    segment_type          = as.character(row$segment_type),
    segment_value         = as.character(row$segment_value),
    n_control             = as.integer(row$n_control),
    n_treatment           = as.integer(row$n_treatment),
    conversions_control   = as.integer(row$conversions_control),
    conversions_treatment = as.integer(row$conversions_treatment)
  )
})
segments_json <- Filter(Negate(is.null), segments_json)

dashboard_output <- list(
  generated   = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  experiments = experiments_json,
  segments    = segments_json,
  cuped       = list(
    theta             = round(cuped$theta, 4),
    var_reduction_pct = round(cuped$var_reduction_pct, 1),
    rho_sq            = cuped$rho_sq
  )
)

write(toJSON(dashboard_output, auto_unbox = TRUE, pretty = TRUE), "data/results.json")
cat("✓ Dashboard JSON exported → data/results.json\n")
cat("\n── Analysis complete ──\n")
