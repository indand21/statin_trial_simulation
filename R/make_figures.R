options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

dir.create("outputs/figures", showWarnings = FALSE, recursive = TRUE)

theme_qsp <- function() {
  theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(color = "#44546A"),
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      strip.text = element_text(face = "bold"),
      axis.title = element_text(face = "bold")
    )
}

save_plot <- function(name, plot, width = 9, height = 6, dpi = 300) {
  ggsave(
    file.path("outputs/figures", name),
    plot,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )
}

# The selected design is read from the pipeline output rather than written into
# this script. v1 selected design D and the current pipeline selects H, and the
# stale literal survived here in a figure subtitle and in the design comparison,
# labelling design D as the context-of-use optimum in published figures.
selected <- read_csv("outputs/optimized_design.csv", show_col_types = FALSE)
selected_id <- selected$design_id[[1]]
# as.integer, because readr returns sample_size as a double and sprintf("%d")
# rejects a non-integral one.
selected_n <- as.integer(selected$sample_size[[1]])
selected_label <- sprintf("Optimized %s (N=%d)", selected_id, selected_n)

# The StatinWISE comparator in Figure 9, held at the sample size it was run at.
reference_id <- "A"
reference_n <- 200L
reference_label <- sprintf("StatinWISE %s (N=%d)", reference_id, reference_n)

# Figure 9 labels rows by design_id alone, so the selected design and the
# comparator must be different designs, not merely a different design/N pair:
# if both were design A, every A row would take the selected label and two
# series would silently collapse into one.
stopifnot(
  "the selected design must differ from the StatinWISE comparator" =
    selected_id != reference_id
)

# Figure 1: model architecture
nodes <- data.frame(
  label = c(
    "Oral dose", "Plasma parent\n+ active metabolites",
    "Muscle acid /\nlactone exposure", "Mevalonate /\nprenylation",
    "Metabolic\nreserve", "Muscle injury /\nrepair",
    "CK + objective\nfunction", "Daily symptom\nscore",
    "Tablet/nocebo", "Background pain,\nactivity, reporting"
  ),
  x = c(1, 2.4, 4.0, 5.6, 7.1, 8.6, 10.2, 11.8, 9.7, 9.7),
  y = c(2.5, 2.5, 2.5, 2.5, 2.5, 2.5, 3.35, 2.5, 1.25, 0.35),
  type = c(
    "PK", "PK", "PK", "Pathway", "Pathway", "Injury",
    "Clinical", "Clinical", "Observation", "Observation"
  )
)
# The injury state drives the daily symptom score directly: in R/qsp_model.R,
# symptom_biology is a saturable function of injury, while creatine kinase is a
# separate downstream readout of the same injury. The earlier edge list routed
# injury to symptoms *through* CK, which asserted that CK causes symptoms.
edges <- data.frame(
  x = c(1.35, 2.9, 4.5, 6.1, 7.6, 9.1, 9.4, 10.0, 10.0),
  xend = c(2.0, 3.6, 5.2, 6.7, 8.2, 9.8, 11.2, 11.4, 11.4),
  y = c(2.5, 2.5, 2.5, 2.5, 2.5, 2.5, 2.5, 1.25, 0.35),
  yend = c(2.5, 2.5, 2.5, 2.5, 2.5, 3.2, 2.5, 2.35, 2.2)
)
p1 <- ggplot() +
  geom_segment(
    data = edges,
    aes(x, y, xend = xend, yend = yend),
    arrow = arrow(length = unit(0.12, "inches")),
    linewidth = 0.55,
    color = "#65758B"
  ) +
  geom_label(
    data = nodes,
    aes(x, y, label = label, fill = type),
    label.size = 0.25,
    size = 3.1,
    lineheight = 0.95,
    color = "#172033"
  ) +
  scale_fill_manual(values = c(
    PK = "#B8D9F2", Pathway = "#C7E9C0", Injury = "#FDD0A2",
    Clinical = "#F7B6D2", Observation = "#D9D2E9"
  )) +
  # The fill legend is wanted, but geom_label draws its text placeholder inside
  # each key; blanking the label leaves a plain swatch.
  guides(fill = guide_legend(override.aes = list(label = ""))) +
  coord_cartesian(xlim = c(0.5, 12.5), ylim = c(0, 4), clip = "off") +
  labs(
    title = "Fit-for-purpose atorvastatin PK-QSP-symptom architecture",
    subtitle = "Mechanistic states drive biological injury; the observation model separately represents nocebo and background symptoms",
    fill = "Module"
  ) +
  theme_void(base_size = 11) +
  theme(
    legend.position = "bottom",
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(color = "#44546A")
  )
save_plot("Figure1_model_architecture.png", p1, 12, 4.8, dpi = 600)

# Figure 2: mechanistic time course
qsp <- read_csv("outputs/qsp_reference_timecourse.csv", show_col_types = FALSE)
qsp_daily <- qsp %>%
  mutate(day = floor(time)) %>%
  group_by(day) %>%
  summarise(
    plasma_parent = mean(plasma_parent),
    muscle_lactone = mean(muscle_lactone),
    mevalonate = mean(mevalonate),
    metabolic_reserve = mean(metabolic_reserve),
    injury = mean(injury),
    symptom_biology = mean(symptom_biology),
    .groups = "drop"
  ) %>%
  mutate(
    plasma_parent = plasma_parent / max(plasma_parent),
    muscle_lactone = muscle_lactone / max(muscle_lactone),
    symptom_biology = symptom_biology / 2.5
  ) %>%
  pivot_longer(-day, names_to = "state", values_to = "relative_value") %>%
  mutate(state = recode(
    state,
    plasma_parent = "Plasma parent (scaled)",
    muscle_lactone = "Muscle lactone (scaled)",
    mevalonate = "Mevalonate fraction",
    metabolic_reserve = "Metabolic reserve",
    injury = "Injury fraction",
    symptom_biology = "Biological symptom drive (scaled)"
  ))
p2 <- ggplot(qsp_daily, aes(day, relative_value, color = state)) +
  annotate(
    "rect",
    xmin = 0, xmax = 56, ymin = -Inf, ymax = Inf,
    fill = "#DCEAF7", alpha = 0.45
  ) +
  geom_line(linewidth = 0.85) +
  scale_color_brewer(palette = "Dark2") +
  scale_y_continuous(limits = c(0, 1.05)) +
  labs(
    title = "Reference 20 mg atorvastatin exposure, injury, and recovery",
    subtitle = "Shaded interval: once-daily treatment; unshaded interval: withdrawal",
    x = "Day", y = "Relative state", color = NULL
  ) +
  theme_qsp()
save_plot("Figure2_qsp_timecourse.png", p2, 10, 6, dpi = 600)

# Figure 3: model qualification
qual <- read_csv("outputs/model_qualification.csv", show_col_types = FALSE)
p3 <- ggplot(qual, aes(observed, predicted, color = passed)) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    width = 0,
    alpha = 0.65
  ) +
  geom_point(size = 3) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "#586174") +
  # show.legend = FALSE: the labels inherit the colour aesthetic, which
  # otherwise adds a stray "a" glyph to every key in the colour legend.
  geom_text(
    aes(label = target_id),
    hjust = -0.08,
    vjust = -0.35,
    size = 2.6,
    check_overlap = TRUE,
    show.legend = FALSE
  ) +
  scale_color_manual(values = c(`TRUE` = "#1B7F3A", `FALSE` = "#B33A3A")) +
  labs(
    title = "Model qualification against published targets",
    subtitle = "Error bars show prespecified acceptance ranges",
    x = "Published target", y = "Model prediction", color = "Within range"
  ) +
  theme_qsp()
save_plot("Figure3_model_qualification.png", p3, 8, 6.5, dpi = 600)

# Figure 4: virtual-population distributions
vpop <- read_csv("outputs/virtual_population.csv", show_col_types = FALSE)
vp_long <- bind_rows(
  data.frame(variable = "Age (years)", value = vpop$age),
  data.frame(variable = "Nocebo effect (VAS)", value = vpop$nocebo_effect),
  data.frame(variable = "Repair half-life (days)", value = vpop$repair_half_days),
  data.frame(variable = "Muscle lactone/acid ratio", value = vpop$lactone_ratio)
)
p4 <- ggplot(vp_long, aes(value)) +
  geom_histogram(bins = 35, fill = "#4C78A8", color = "white") +
  facet_wrap(~variable, scales = "free", ncol = 2) +
  labs(
    title = "Qualified 5,000-patient virtual population",
    subtitle = "Distributions retain PK, recovery, nocebo, and demographic heterogeneity",
    x = NULL, y = "Virtual patients"
  ) +
  theme_qsp()
save_plot("Figure4_virtual_population.png", p4, 9, 6.5, dpi = 600)

# Figure 5: utility frontier
rank_all <- read_csv("outputs/design_ranking_all.csv", show_col_types = FALSE)
rank_selected_n <- rank_all %>% filter(sample_size == selected_n)
p5 <- ggplot(
  rank_selected_n,
  aes(mean_participant_months, robust_utility, color = design_id)
) +
  geom_point(aes(size = mean_population_score), alpha = 0.9) +
  # show.legend = FALSE: see Figure 3; the inherited colour aesthetic would
  # otherwise add an "a" glyph to each design key.
  geom_text(aes(label = design_id), vjust = -1, size = 3.2, show.legend = FALSE) +
  scale_size_continuous(range = c(3, 8)) +
  labs(
    title = sprintf(
      "Design utility versus participant burden at N = %d", selected_n
    ),
    subtitle = sprintf(
      paste(
        "Design %s is the context-of-use optimum;",
        "larger points have stronger population performance"
      ),
      selected_id
    ),
    x = "Mean participant-months", y = "Robust utility",
    color = "Design", size = "Population score"
  ) +
  theme_qsp()
save_plot("Figure5_design_utility_frontier.png", p5, 9, 6, dpi = 600)

# Figure 6: scenario utility heatmap at the selected sample size
utility_all <- read_csv("outputs/design_utility_all.csv", show_col_types = FALSE)
heat <- utility_all %>%
  filter(sample_size == selected_n) %>%
  mutate(
    design_id = factor(design_id, levels = sort(unique(design_id))),
    scenario = factor(scenario, levels = rev(unique(scenario)))
  )
p6 <- ggplot(heat, aes(design_id, scenario, fill = utility)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_viridis_c(option = "C", limits = c(0, max(heat$utility))) +
  labs(
    title = "Utility stability across biological and operational scenarios",
    subtitle = sprintf(
      paste(
        "All designs evaluated with 1,000 replicated virtual trials",
        "per scenario at N = %d"
      ),
      selected_n
    ),
    x = "Design", y = NULL, fill = "Utility"
  ) +
  theme_qsp()
save_plot("Figure6_scenario_utility_heatmap.png", p6, 9, 7)

# Figure 7: washout
wash <- read_csv("outputs/washout_analysis.csv", show_col_types = FALSE)
p7a <- ggplot(wash, aes(washout_days)) +
  geom_line(aes(y = median_residual, color = "Median"), linewidth = 0.9) +
  geom_line(aes(y = p90_residual, color = "90th percentile"), linewidth = 0.9) +
  geom_line(aes(y = p95_residual, color = "95th percentile"), linewidth = 0.9) +
  geom_hline(yintercept = 0.05, linetype = 2, color = "#B33A3A") +
  scale_y_log10() +
  labs(
    x = "Washout (days)", y = "Residual injury fraction (log scale)",
    color = NULL
  ) +
  theme_qsp()
p7b <- ggplot(wash, aes(washout_days, proportion_below_5pct)) +
  geom_line(color = "#2A6FBB", linewidth = 0.9) +
  geom_point(color = "#2A6FBB") +
  geom_hline(yintercept = c(0.90, 0.95), linetype = 2, color = "#B33A3A") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(
    x = "Washout (days)", y = "Patients with <5% residual injury"
  ) +
  theme_qsp()
p7 <- (p7a | p7b) +
  plot_annotation(
    title = "A universal fixed washout is impractical for the slow-recovery tail",
    subtitle = "The model supports no-tablet recovery periods plus individualized extension"
  )
save_plot("Figure7_washout_analysis.png", p7, 11, 5.5, dpi = 600)

# Figure 8: global sensitivity
sens <- read_csv("outputs/global_sensitivity_indices.csv", show_col_types = FALSE) %>%
  mutate(abs_rho = abs(spearman_rho)) %>%
  group_by(endpoint) %>%
  slice_max(abs_rho, n = 5, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    label = paste(parameter, endpoint, sep = " | "),
    label = reorder(label, spearman_rho)
  )
p8 <- ggplot(sens, aes(spearman_rho, label, fill = endpoint)) +
  geom_col() +
  geom_vline(xintercept = 0, color = "#444444") +
  labs(
    title = "Dominant uncertainty drivers",
    subtitle = "Rank correlations from 3,000 Latin-hypercube parameter sets",
    x = "Spearman sensitivity index", y = NULL, fill = "Endpoint"
  ) +
  theme_qsp()
save_plot("Figure8_global_sensitivity.png", p8, 10, 7, dpi = 600)

# Figure 9: final protocol versus StatinWISE reference
perf <- read_csv("outputs/design_performance_all.csv", show_col_types = FALSE)
key <- perf %>%
  filter(
    (design_id == selected_id & sample_size == selected_n) |
      (design_id == reference_id & sample_size == reference_n)
  ) %>%
  filter(scenario %in% c(
    "null", "susceptible_05", "susceptible_10", "susceptible_20",
    "delayed_onset", "slow_recovery", "informative_dropout"
  )) %>%
  mutate(
    design = ifelse(design_id == selected_id, selected_label, reference_label)
  )
# outputs/optimized_design_operating_characteristics.csv is written by
# run_pipeline.R from the design it actually selects. This script used to
# rewrite it from a hard-coded design D, so running the documented command
# order left the file describing a design the pipeline had not selected and
# broke the "Selected-design scenario coverage" check in validate_project.R.
# Figures do not own that file; it is deliberately not written here.
key_long <- key %>%
  select(
    scenario, design, power_or_type1, coverage,
    analyzable_rate, dropout_rate
  ) %>%
  pivot_longer(
    c(power_or_type1, coverage, analyzable_rate, dropout_rate),
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(metric = recode(
    metric,
    power_or_type1 = "Power / type-I error",
    coverage = "95% coverage",
    analyzable_rate = "Analyzable",
    dropout_rate = "Dropout"
  ))
p9 <- ggplot(key_long, aes(scenario, value, fill = design)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.68) +
  facet_wrap(~metric, scales = "free_y", ncol = 2) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = setNames(
    c("#2A6FBB", "#F28E2B"),
    c(selected_label, reference_label)
  )) +
  labs(
    title = "Optimized design versus the StatinWISE reference",
    # Descriptive rather than interpretive: the previous subtitle described
    # design D ("the shorter three-condition design improves retention"), which
    # is not true of the 56-day design the pipeline now selects.
    subtitle = paste(
      "Three-condition design versus the two-condition StatinWISE reference,",
      "each at the sample size it was evaluated at"
    ),
    x = NULL, y = NULL, fill = NULL
  ) +
  theme_qsp() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))
save_plot("Figure9_operating_characteristics.png", p9, 11, 7, dpi = 600)

cat("Figures complete\n")

