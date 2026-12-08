library(tidyverse)
library(broom)

set.seed(123)

doses <- c(0, 0.25, 0.5, 1, 2, 3.5, 5, 7, 10)
n_reps <- 6

sim_data <- expand_grid(
  strain = c("Wild-Type (WF)", "Resistant Mutant (MF)"),
  concentration = doses,
  rep = seq_len(n_reps)
) %>%
  mutate(
    true_ic50 = if_else(strain == "Wild-Type (WF)", 3.5, 6.8),
    true_hill = if_else(strain == "Wild-Type (WF)", 1.3, 1.0),
    viability = pmin(100, pmax(0, 100 / (1 + (concentration / true_ic50)^true_hill) + rnorm(n(), sd = 4.0)))
  )

fit_strain <- function(df) {
  fit <- nls(
    viability ~ 100 / (1 + (concentration / ic50)^hill),
    data = df,
    start = list(ic50 = median(df$concentration), hill = 1.0),
    lower = c(ic50 = 1e-4, hill = 0.05),
    algorithm = "port"
  )

  grid <- tibble(concentration = seq(0, 10, length.out = 200)) %>%
    mutate(fitted_viability = predict(fit, newdata = .))

  params <- tidy(fit) %>%
    select(term, estimate, std.error, p.value)

  list(grid = grid, params = params)
}

models <- sim_data %>%
  group_by(strain) %>%
  group_split() %>%
  set_names(c("Wild-Type (WF)", "Resistant Mutant (MF)")) %>%
  map(fit_strain)

fitted_curves <- map_dfr(models, "grid", .id = "strain")
ic50_summary <- map_dfr(models, "params", .id = "strain")

dir.create("results", showWarnings = FALSE)
write_csv(ic50_summary, "results/fitted_parameters.csv")

ic50_points <- ic50_summary %>%
  filter(term == "ic50") %>%
  mutate(
    viability = 50,
    label = sprintf("IC50 ≈ %.2f µM", estimate)
  )

p <- ggplot() +
  geom_hline(yintercept = 50, linetype = "dashed", color = "grey65", linewidth = 0.6) +
  geom_point(
    data = sim_data,
    aes(x = concentration, y = viability, color = strain),
    alpha = 0.55, size = 2
  ) +
  geom_line(
    data = fitted_curves,
    aes(x = concentration, y = fitted_viability, color = strain),
    linewidth = 1.25
  ) +
  geom_point(
    data = ic50_points,
    aes(x = estimate, y = viability, color = strain),
    size = 3.2, shape = 21, fill = "white", stroke = 1.5
  ) +
  geom_label(
    data = ic50_points,
    aes(x = estimate, y = viability, label = label, color = strain),
    nudge_y = 11, show.legend = FALSE, size = 3.3, fill = "white", alpha = 0.9
  ) +
  scale_color_manual(values = c("Wild-Type (WF)" = "#2b5c8f", "Resistant Mutant (MF)" = "#d95f02")) +
  coord_cartesian(ylim = c(0, 108)) +
  labs(
    title = "Nonlinear Hill Curve Fitting for Drug Resistance Profiling",
    subtitle = "Estimated IC50 shift between Wild-Type (WF) and Resistant Mutant (MF) replicates",
    x = "Drug Concentration (µM)",
    y = "Cell Viability (%)",
    color = "Cohort"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")

ggsave("results/resistance_curves.png", plot = p, width = 8, height = 5.2, dpi = 300)
