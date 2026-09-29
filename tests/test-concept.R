library(climniche)

# The two sites in the conceptual figure share one displacement and reference.
current <- as.matrix(expand.grid(
  climate_x = seq(-3, 3, length.out = 81),
  climate_y = seq(-3, 3, length.out = 81)
))
location_weights <- exp(-rowSums(current^2) / 2)
reference <- fit_climniche_reference(
  current,
  occupied = location_weights,
  A = diag(2),
  scale = FALSE,
  preprocess = FALSE,
  boundary = 0.95
)
boundary <- reference$boundary_distance
current_sites <- boundary * rbind(A = c(-0.30, 0.40), B = c(0.75, 0.40))
colnames(current_sites) <- colnames(current)
future_sites <- sweep(current_sites, 2, c(0.60 * boundary, 0), "+")
fit <- project_climniche(reference, future_sites, current = current_sites)

stopifnot(
  identical(fit$A, reference$A),
  identical(fit$center, reference$center),
  identical(fit$boundary_distance, boundary),
  max(abs(fit$climate_change_amount - 0.60 * boundary)) < 1e-12,
  abs(fit$niche_distance_change[1]) < 1e-12,
  abs(fit$climate_reconfiguration[1] - fit$climate_change_amount[1]) < 1e-12,
  fit$niche_boundary_exceedance[1] == 0,
  fit$niche_distance_change[2] > 0,
  fit$niche_boundary_exceedance[2] > 0,
  max(abs(fit$climate_change_amount^2 - fit$niche_distance_change^2 -
    fit$climate_reconfiguration^2)) < 1e-12
)

# The gold fraction is calculated using the original location weights.
future <- sweep(current, 2, c(0.60 * boundary, 0), "+")
distribution_fit <- project_climniche(reference, future)
range_summary <- climniche_range_summary(distribution_fit)
exceedance <- distribution_fit$niche_boundary_exceedance
expected_fraction <- sum(location_weights[exceedance > 0]) / sum(location_weights)
stopifnot(
  identical(distribution_fit$occupied_weight, location_weights),
  abs(range_summary$exposed_fraction - expected_fraction) < 1e-12,
  abs(range_summary$range_wide_relative_exceedance -
    range_summary$exposed_fraction *
    range_summary$conditional_relative_exceedance) < 1e-12
)
