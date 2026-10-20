library(climniche)

sim <- simulate_climniche(n = 120, seed = 24)
fit <- fit_climniche(sim$current, sim$future_away, occupied = sim$occupied)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  overview <- plot_climniche_summary_figure(fit)
  with_contributions <- plot_climniche_summary_figure(fit, include_contributions = TRUE)
  if (requireNamespace("patchwork", quietly = TRUE)) {
    stopifnot(length(overview) == 3L, inherits(with_contributions, "patchwork"))
    stopifnot(identical(overview[[3]]$labels$title, "(c) Weighted metric distributions"))
    patchwork::patchworkGrob(with_contributions)
    ggplot2::ggplot_build(overview[[1]])
    ggplot2::ggplot_build(overview[[2]])
    ggplot2::ggplot_build(overview[[3]])
  } else {
    stopifnot(identical(names(overview), c("exposure", "reconfiguration", "metrics")))
    stopifnot("variables" %in% names(with_contributions))
  }
  stopifnot(inherits(try(plot_climniche_summary_figure(
    fit, include_contributions = NA
  ), silent = TRUE), "try-error"))
}

if (requireNamespace("ggplot2", quietly = TRUE) &&
    requireNamespace("terra", quietly = TRUE)) {
  layer <- terra::rast(nrows = 2, ncols = 3, xmin = 0, xmax = 3,
                       ymin = 0, ymax = 2, crs = "EPSG:4326")
  original_values <- c(-1, -0.5, 0, 1, 4, 4.012)
  terra::values(layer) <- original_values
  palette <- c("#2166ac", "#f7f7f7", "#b2182b")
  mapped <- plot_climniche_map(
    layer, symmetric = FALSE, limits = c(-1, 4), breaks = -1:4,
    colours = palette
  )
  scale <- mapped$scales$get_scales("fill")
  stopifnot(identical(scale$limits, c(-1, 4)), 0 %in% scale$get_breaks(),
            identical(toupper(scale$map(c(-1, 0, 4))), toupper(palette)),
            identical(scale$map(4.012), scale$map(4)),
            identical(mapped$data$value, original_values),
            nrow(ggplot2::ggplot_build(mapped)$data[[1]]) == 6L)

  observed <- plot_climniche_map(layer, symmetric = FALSE)
  stopifnot(identical(observed$scales$get_scales("fill")$limits, range(original_values)))
  positive <- layer
  terra::values(positive) <- seq_len(6)
  positive_map <- plot_climniche_map(positive, symmetric = FALSE)
  stopifnot(identical(positive_map$scales$get_scales("fill")$limits, c(0, 6)))
  negative_map <- plot_climniche_map(-positive, symmetric = FALSE)
  stopifnot(identical(negative_map$scales$get_scales("fill")$limits, c(-6, 0)))

  spatial_fit <- fit
  metrics <- c("climate_change_amount", "niche_distance_change",
               "climate_reconfiguration", "niche_boundary_exceedance")
  spatial_fit$rasters <- stats::setNames(rep(list(layer), 4), metrics)
  maps <- plot_climniche_maps(
    spatial_fit, legend_position = "bottom",
    metric_options = list(niche_distance_change = list(
      symmetric = FALSE, limits = c(-1, 4), breaks = -1:4, colours = palette
    ))
  )
  shift <- if (inherits(maps, "patchwork")) maps[[2]] else maps[["niche_distance_change"]]
  stopifnot(identical(shift$scales$get_scales("fill")$limits, c(-1, 4)),
            identical(toupper(shift$scales$get_scales("fill")$map(0)), "#F7F7F7"))
  stopifnot(inherits(try(plot_climniche_maps(
    spatial_fit, metric_options = list(niche_distance_change = list(x = layer))
  ), silent = TRUE), "try-error"))

  exceedance <- layer
  terra::values(exceedance) <- c(0, 0.1, 0.5, 2, 5, 10)
  log_map <- plot_climniche_map(
    exceedance, metric = "niche_boundary_exceedance", colour_transform = "log1p",
    colours = c("#bdbdbd", "#fff0cb", "#e5ad46", "#9b4d22"),
    colour_values = c(0, 0.00001, 0.1, 1), breaks = c(0, 0.5, 2, 5, 10)
  )
  stopifnot(identical(log_map$data$value, terra::values(exceedance)[, 1]),
            nrow(ggplot2::ggplot_build(log_map)$data[[1]]) == 6L)
}
