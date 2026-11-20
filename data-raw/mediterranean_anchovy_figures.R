pkgload::load_all(".")
library(ggplot2)
library(patchwork)
library(terra)
library(sf)
sf_use_s2(FALSE)

case_run <- Sys.getenv("CLIMNICHE_CASE_RUN", "20260619_zscore_example")
run_dir <- file.path("output", "mediterranean_anchovy", case_run)
series <- readRDS(file.path(run_dir, "anchovy_climniche_series.rds"))
fit <- series$fits[["ssp245_2050"]]
template <- rast(file.path(run_dir, "anchovy_climate_change_amount.tif"))

# Restore map layers from the saved results, without refitting the model.
metrics <- c("climate_change_amount", "niche_distance_change",
             "climate_reconfiguration", "niche_boundary_exceedance")
fit$rasters <- setNames(lapply(metrics, function(metric) {
  layer <- template
  values(layer) <- NA_real_
  layer[fit$cell_index] <- fit[[metric]]
  layer
}), metrics)
occupied <- template
values(occupied) <- 0
occupied[fit$cell_index] <- fit$occupied_weight

boundary <- st_read("data-raw/mediterranean_iho_mrgid1905.geojson", quiet = TRUE)
boundary <- st_transform(st_make_valid(boundary), 4326)
bbox <- st_bbox(boundary)
land <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
land <- suppressWarnings(st_crop(st_transform(land, 4326), bbox))

maps <- plot_climniche_maps(
  fit, occupied = occupied, occupied_only = TRUE,
  legend_position = "bottom", degree_labels = "hemisphere",
  metric_options = list(
    niche_distance_change = list(
      limits = c(-1, 4), breaks = -1:4, symmetric = FALSE,
      colours = c("#2166ac", "#f7f7f7", "#b2182b")
    ),
    niche_boundary_exceedance = list(
      colour_transform = "log1p",
      colours = c("#bdbdbd", "#fff0cb", "#e5ad46", "#9b4d22"),
      colour_values = c(0, 0.00001, 0.1, 1), breaks = c(0, 0.5, 2, 5, 10)
    )
  )
)

# Use the same geographic extent and coastline in all four panels.
geographic_context <- function(plot) {
  plot +
    geom_sf(data = land, fill = "#f1f1f1", colour = NA, inherit.aes = FALSE) +
    geom_sf(data = boundary, fill = NA, colour = "#333333", linewidth = 0.18,
            inherit.aes = FALSE) +
    coord_sf(xlim = bbox[c("xmin", "xmax")], ylim = bbox[c("ymin", "ymax")],
             crs = st_crs(4326), default_crs = st_crs(4326), expand = FALSE) +
    scale_x_continuous(breaks = c(-5, 10, 25), labels = function(x) {
      paste0(abs(x), "\u00b0", ifelse(x < 0, "W", "E"))
    }) +
    scale_y_continuous(breaks = c(30, 35, 40, 45), labels = function(x) {
      paste0(x, "\u00b0N")
    }) +
    labs(x = NULL, y = NULL) +
    guides(fill = guide_colourbar(barwidth = unit(30, "mm"),
                                  barheight = unit(2.3, "mm"))) +
    theme(text = element_text(family = "Arial", colour = "black"),
          plot.title = element_text(size = 8.5, face = "bold", margin = margin(b = 5)),
          axis.text = element_text(size = 6.5, colour = "black"),
          legend.text = element_text(size = 6.5, colour = "black"),
          legend.box.spacing = unit(2, "mm"),
          plot.margin = margin(3, 4, 3, 4))
}
for (index in seq_along(metrics)) maps[[index]] <- geographic_context(maps[[index]])

summary_figure <- plot_climniche_summary_figure(
  fit, scope = "current", plane_bins = 45, title = NULL
)

contribution <- climniche_dominant_contribution(fit, scope = "current")
manifest <- read.csv("inst/extdata/mediterranean_anchovy/anchovy_biooracle_layer_manifest.csv")
variable_labels <- setNames(manifest$label, manifest$variable)
variable_colours <- c(temperature_mean = "#0072B2", temperature_range = "#D55E00",
                      salinity_range = "#009E73", ph_mean = "#CC79A7",
                      sea_water_speed_mean = "#56B4E9", sea_water_speed_range = "#6A3D9A")
contribution_maps <- plot_climniche_dominant_contribution(
  contribution, type = "both", variable_labels = variable_labels,
  colours = unname(variable_colours[contribution$variables]),
  legend_variables = names(variable_colours), legend_position = "bottom"
)
for (index in 1:2) {
  contribution_maps[[index]] <- geographic_context(contribution_maps[[index]]) +
    labs(fill = NULL)
}
contribution_maps[[2]] <- contribution_maps[[2]] + labs(title = "(c) Dominance share")
contribution_maps[[1]] <- contribution_maps[[1]] + labs(title = "(b) Dominant climatic contribution") +
  guides(fill = guide_legend(ncol = 2, byrow = TRUE)) +
  theme(legend.key.height = unit(2.5, "mm"), legend.key.width = unit(3.5, "mm"))
contribution_maps <- wrap_plots(contribution_maps[[1]], contribution_maps[[2]],
                                ncol = 2, widths = c(1, 1))
contribution_summary <- summary(contribution)
contribution_summary$label <- unname(variable_labels[contribution_summary$variable])
contribution_summary <- contribution_summary[order(contribution_summary$mean_absolute_share,
                                                   decreasing = TRUE), ]
contribution_summary$label <- factor(contribution_summary$label,
                                     levels = rev(contribution_summary$label))
contribution_bar <- ggplot(contribution_summary, aes(mean_absolute_share, label, fill = variable)) +
  geom_col(width = 0.65) + scale_fill_manual(values = variable_colours, guide = "none") +
  scale_x_continuous(labels = function(x) paste0(round(100 * x), "%")) +
  labs(title = "(a) Distribution-wide climatic contributions",
       x = "Mean absolute contribution share", y = NULL) +
  theme_classic(base_size = 7.5, base_family = "Arial") +
  theme(text = element_text(colour = "black"),
        axis.text = element_text(colour = "black"),
        plot.title = element_text(face = "bold", size = 8.5))
contribution_figure <- contribution_bar / contribution_maps +
  plot_layout(heights = c(0.9, 1.05))

save_figure <- function(plot, name, height) {
  file <- file.path("vignettes", "figures", name)
  ggsave(paste0(file, ".png"), plot, width = 183, height = height, units = "mm",
         device = ragg::agg_png, dpi = 600, bg = "white")
  ggsave(paste0(file, ".pdf"), plot, width = 183, height = height, units = "mm",
         device = cairo_pdf, family = "Arial")
}
save_figure(maps, "anchovy-mediterranean-maps", 132)
save_figure(summary_figure, "anchovy-climniche-summary", 145)
save_figure(contribution_figure, "anchovy-climniche-contributions", 132)
case_dir <- file.path("inst", "extdata", "mediterranean_anchovy")
write_case <- function(x, suffix) {
  write.csv(x, file.path(case_dir, paste0("anchovy_climniche_", suffix, ".csv")),
            row.names = FALSE)
}
report <- climniche_report(fit, species = "European anchovy", scope = "current")
write_case(climniche_summary(fit, scope = "current"), "metric_summary")
write_case(report$descriptor_summary, "descriptor_proportions")
write_case(report$top_variables, "variable_contributions")
settings <- read.csv(file.path(run_dir, "anchovy_climniche_fit_settings.csv"))
for (name in names(fit$descriptor_settings)) {
  settings$value[settings$setting == name] <- as.character(fit$descriptor_settings[[name]])
}
write_case(settings, "fit_settings")
write.csv(contribution_summary[, c("variable", "label", "mean_absolute_share",
                                   "mean_signed_contribution", "positive_contribution_fraction",
                                   "dominant_weight_fraction", "mean_dominant_share")],
          "inst/extdata/mediterranean_anchovy/anchovy_climniche_dominant_contributions.csv",
          row.names = FALSE)
