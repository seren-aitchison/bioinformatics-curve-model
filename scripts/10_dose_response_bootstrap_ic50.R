library(tidyverse)

dir.create("results", showWarnings = FALSE)
set.seed(42)

# Reconstruct a reproducible dose-response dataset across sensitive (WT) and resistant (MUT) cohorts
# Model: response = top / (1 + (conc / ic50)^hill_slope)
doses <- c(0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100, 300, 1000)

simulate_cohort <- function(cohort_name, true_ic50, true_hill, n_replicates = 3) {
  map_dfr(seq_len(n_replicates), function(rep_id) {
    noise <- rnorm(length(doses), mean = 0, sd = 2.5)
    resp <- 100 / (1 + (doses / true_ic50)^true_hill) + noise
    resp <- pmin(pmax(resp, 0), 105)
    tibble(
      cohort = cohort_name,
      replicate = rep_id,
      conc = doses,
      log10_conc = log10(doses),
      response = resp
    )
  })
}

dr_df <- bind_rows(
  simulate_cohort("Wild-Type (Sensitive)", true_ic50 = 12.0, true_hill = 1.15, n_replicates = 4),
  simulate_cohort("Resistant Mutant",      true_ic50 = 145.0, true_hill = 0.95, n_replicates = 4)
)

write_csv(dr_df, "results/dose_response_bootstrap_input.csv")

fit_hill_params <- function(df_sub) {
  start_ic50 <- median(df_sub$conc, na.rm = TRUE)
  fit <- tryCatch(
    nls(
      response ~ 100 / (1 + (conc / ic50)^hill),
      data = df_sub,
      start = list(ic50 = start_ic50, hill = 1.0),
      lower = c(ic50 = 1e-4, hill = 0.1),
      upper = c(ic50 = 1e6, hill = 10.0),
      algorithm = "port"
    ),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    return(tibble(ic50 = NA_real_, hill = NA_real_))
  }
  co <- coef(fit)
  tibble(ic50 = unname(co["ic50"]), hill = unname(co["hill"]))
}

n_boot <- 250L
boot_results <- map_dfr(unique(dr_df$cohort), function(coh) {
  sub_all <- dr_df %>% filter(cohort == coh)
  n_rows <- nrow(sub_all)

  map_dfr(seq_len(n_boot), function(b) {
    idx_b <- sample(seq_len(n_rows), size = n_rows, replace = TRUE)
    par_b <- fit_hill_params(sub_all[idx_b, ])
    mutate(par_b, cohort = coh, boot_id = b)
  })
}) %>%
  filter(!is.na(ic50), is.finite(ic50), !is.na(hill), is.finite(hill))

ci_summary <- boot_results %>%
  group_by(cohort) %>%
  summarise(
    n_valid_boot = n(),
    ic50_median = round(median(ic50), 2),
    ic50_ci95_low = round(quantile(ic50, 0.025), 2),
    ic50_ci95_high = round(quantile(ic50, 0.975), 2),
    hill_median = round(median(hill), 3),
    hill_ci95_low = round(quantile(hill, 0.025), 3),
    hill_ci95_high = round(quantile(hill, 0.975), 3),
    .groups = "drop"
  )

write_csv(ci_summary, "results/dose_response_bootstrap_ci.csv")
print(ci_summary)

p_boot_ic50 <- ggplot(boot_results, aes(x = cohort, y = log10(ic50), fill = cohort)) +
  geom_boxplot(alpha = 0.75, outlier.alpha = 0.25, width = 0.45, show.legend = FALSE) +
  labs(
    title = "Bootstrap Uncertainty in Estimated IC50 Across Cohorts",
    subtitle = sprintf("%d bootstrap resamples per cohort; nonlinear Hill model fit via nls()", n_boot),
    x = NULL,
    y = "log10(Estimated IC50)"
  ) +
  theme_minimal(base_size = 12)

ggsave("results/dose_response_bootstrap_ic50.png", plot = p_boot_ic50, width = 7.8, height = 5.0, dpi = 300)
