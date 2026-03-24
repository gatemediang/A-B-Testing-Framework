# ============================================================
#  ExperimentIQ — A/B Testing Framework
#  Dataset Generator + Full Statistical Analysis
#  Author: Data Analyst Capstone 2026
# ============================================================

set.seed(42)   # Reproducible results

library(dplyr)
library(tibble)
library(readr)

# ── 1. EXPERIMENT PARAMETERS ────────────────────────────────
experiments <- list(
  EXP001 = list(
    name        = "Onboarding Flow Redesign",
    metric      = "trial_to_paid_conversion",
    p_control   = 0.1197,   # 12% baseline
    p_treatment = 0.1360,   # 13.6% treatment
    n_control   = 4823,
    n_treatment = 4911,
    days        = 21
  ),
  EXP002 = list(
    name        = "Pricing Page CTA Colour",
    metric      = "cta_click_through",
    p_control   = 0.1196,
    p_treatment = 0.1258,
    n_control   = 3210,
    n_treatment = 3187,
    days        = 14
  ),
  EXP003 = list(
    name        = "In-App Upgrade Nudge",
    metric      = "upgrade_rate",
    p_control   = 0.0698,
    p_treatment = 0.0869,
    n_control   = 1820,
    n_treatment = 1794,
    days        = 7
  )
)

# ── 2. GENERATE USER-LEVEL DATA ──────────────────────────────
generate_users <- function(exp_id, exp) {
  n_total <- exp$n_control + exp$n_treatment

  tibble(
    experiment_id   = exp_id,
    user_id         = paste0("USR-", sample(1e6:9e6, n_total)),
    variant         = c(rep("control",   exp$n_control),
                        rep("treatment", exp$n_treatment)),
    converted       = c(
      rbinom(exp$n_control,   1, exp$p_control),
      rbinom(exp$n_treatment, 1, exp$p_treatment)
    ),
    # Pre-experiment covariate (for CUPED)
    pre_exp_activity = rnorm(n_total, mean = 5.2, sd = 2.1),
    # Segments
    device          = sample(c("mobile","desktop"), n_total, replace=TRUE, prob=c(.38,.62)),
    user_type       = sample(c("new","returning"),  n_total, replace=TRUE, prob=c(.45,.55)),
    plan            = sample(c("free","paid"),       n_total, replace=TRUE, prob=c(.66,.34)),
    region          = sample(c("NA","EMEA","APAC","LATAM"), n_total, replace=TRUE,
                             prob=c(.44,.39,.12,.05)),
    # Day of assignment (for timeline)
    day_assigned    = sample(1:exp$days, n_total, replace=TRUE),
    # Session data
    session_duration_sec = round(rnorm(n_total, mean=240, sd=95), 0),
    pages_viewed         = pmax(1, round(rnorm(n_total, mean=4.2, sd=2.1)))
  )
}

users <- bind_rows(lapply(names(experiments), function(id) {
  generate_users(id, experiments[[id]])
}))

write_csv(users, "data/ab_users.csv")
cat("✓ Generated", nrow(users), "user rows → data/ab_users.csv\n")

# ── 3. DAILY AGGREGATE TABLE ─────────────────────────────────
daily <- users %>%
  group_by(experiment_id, variant, day_assigned) %>%
  summarise(
    n          = n(),
    conversions = sum(converted),
    conv_rate  = round(mean(converted), 6),
    .groups    = "drop"
  ) %>%
  arrange(experiment_id, variant, day_assigned)

write_csv(daily, "data/ab_daily.csv")
cat("✓ Generated daily aggregates → data/ab_daily.csv\n")

# ── 4. SEGMENT TABLE ─────────────────────────────────────────
segments <- users %>%
  filter(experiment_id == "EXP001") %>%
  tidyr::pivot_longer(cols = c(device, user_type, plan, region),
                      names_to = "segment_type", values_to = "segment_value") %>%
  group_by(segment_type, segment_value, variant) %>%
  summarise(n = n(), conversions = sum(converted),
            conv_rate = round(mean(converted), 6), .groups = "drop")

write_csv(segments, "data/ab_segments.csv")
cat("✓ Generated segment breakdowns → data/ab_segments.csv\n")

cat("\n── Dataset generation complete ──\n")
