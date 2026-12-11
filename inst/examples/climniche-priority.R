library(climniche)

case_dir <- system.file("extdata", "mediterranean_anchovy", package = "climniche")
cells <- read.csv(file.path(case_dir, "anchovy_climniche_input_sample.csv"))
weights <- read.csv(file.path(case_dir, "anchovy_climniche_sensitivity_weights.csv"))
settings <- read.csv(file.path(case_dir, "anchovy_presence_background_sdm_settings.csv"))
cutoff <- as.numeric(settings$value[settings$setting == "sdm_threshold"])

# Compare present and projected climates at the sampled locations.
vars <- weights$variable
current <- as.matrix(cells[paste0(vars, "_current")])
future <- as.matrix(cells[paste0(vars, "_future")])
colnames(current) <- colnames(future) <- vars
fit <- fit_climniche(current, future, occupied = cells$sdm_suitability,
                     occupied_threshold = cutoff, preprocess = FALSE,
                     sensitivity = setNames(weights$sensitivity_weight, vars))

# Which suitable locations combine high suitability with a large outward shift?
priority <- climniche_priority(fit, criterion_name = "Current SDM suitability")
print(summary(priority))
front <- which(priority$table$pareto_rank == 1L)
print(cbind(cells[front, c("longitude", "latitude", "sdm_suitability")],
            niche_distance_change = fit$niche_distance_change[front]))

if (requireNamespace("ggplot2", quietly = TRUE)) {
  print(plot_climniche_priority(priority, type = "plane"))
}
