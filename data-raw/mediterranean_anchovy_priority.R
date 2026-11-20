pkgload::load_all(".")
library(ggplot2)
library(patchwork)
library(sf)
library(terra)

sf::sf_use_s2(FALSE)

case_run <- Sys.getenv("CLIMNICHE_CASE_RUN", "20260619_zscore_example")
run_dir <- file.path("output", "mediterranean_anchovy", case_run)
series <- readRDS(file.path(run_dir, "anchovy_climniche_series.rds"))
fit <- series$fits[["ssp245_2050"]]

# Replace the saved terra pointer with the map template on disk.
fit$rasters <- list(
  climate_change_amount = rast(
    file.path(run_dir, "anchovy_climate_change_amount.tif")
  )
)

# Higher SDM suitability with a larger positive niche shift.
positive_shift <- climniche_priority(
  fit,
  exposure = "niche_distance_change",
  criterion_name = "Current SDM suitability",
  scope = "current",
  positive_only = TRUE,
  exposure_direction = "maximize"
)

# Higher SDM suitability with less climatic displacement.
low_displacement <- climniche_priority(
  fit,
  exposure = "climate_change_amount",
  criterion_name = "Current SDM suitability",
  scope = "current",
  positive_only = FALSE,
  exposure_direction = "minimize"
)

priority_summary <- function(x, profile) {
  diagnostics <- summary(x)$diagnostics
  data.frame(
    profile = profile,
    exposure = x$exposure_label,
    exposure_direction = x$exposure_direction,
    criterion = x$criterion_label,
    ranked_cells = sum(x$table$included),
    pareto_fronts = nrow(x$front_sizes),
    first_front_cells = x$front_sizes$n[1],
    first_front_fraction = diagnostics$first_front_fraction,
    objective_rank_correlation = diagnostics$objective_rank_correlation
  )
}

case_summary <- rbind(
  priority_summary(positive_shift, "Positive Niche Distance Shift"),
  priority_summary(
    low_displacement,
    "Low Climatic Displacement"
  )
)
write.csv(
  case_summary,
  file.path(
    "inst", "extdata", "mediterranean_anchovy",
    "anchovy_climniche_priority_summary.csv"
  ),
  row.names = FALSE
)

region_file <- file.path("data-raw", "mediterranean_iho_mrgid1905.geojson")
med_boundary <- st_read(region_file, quiet = TRUE)
med_boundary <- st_transform(med_boundary, 4326)
med_boundary <- st_make_valid(med_boundary)
med_boundary <- st_as_sf(st_union(med_boundary))
med_bbox <- st_bbox(med_boundary)
med_bbox["ymin"] <- med_bbox["ymin"] - 0.75

world <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
world <- st_transform(world, 4326)
world <- suppressWarnings(st_crop(world, med_bbox))

priority_row <- function(priority, plane_title, map_title) {
  plane <- plot_climniche_priority(priority, type = "plane",
                                   max_points = sum(priority$table$included)) +
    labs(title = plane_title, subtitle = NULL) +
    theme(legend.position = "none",
          aspect.ratio = unname((med_bbox["ymax"] - med_bbox["ymin"]) /
            (med_bbox["xmax"] - med_bbox["xmin"]) /
            cos(mean(med_bbox[c("ymin", "ymax")]) * pi / 180)))
  map <- plot_climniche_priority(priority, type = "map", study_region = med_boundary,
                                 front_group_km = 60, front_count_breaks = c(3, 7, 14),
                                 degree_labels = "hemisphere") +
    coord_sf(xlim = med_bbox[c("xmin", "xmax")], ylim = med_bbox[c("ymin", "ymax")],
             crs = st_crs(4326), default_crs = st_crs(4326), expand = FALSE) +
    labs(title = map_title, x = NULL, y = NULL) +
    guides(fill = guide_colourbar(order = 1, title.position = "top",
                                  barwidth = grid::unit(27, "mm"), barheight = grid::unit(2.3, "mm"))) +
    theme(legend.key.width = grid::unit(3, "mm"), legend.spacing.x = grid::unit(2, "mm"),
          legend.box = "horizontal")
  # Draw the land behind the ranked locations and their symbols.
  background <- ggplot() + geom_sf(data = world, fill = "#eeeeee", colour = NA,
                                    inherit.aes = FALSE)
  map$layers <- c(background$layers, map$layers)
  list(plane, map)
}
hot <- priority_row(positive_shift, "(a) Suitability and distance shift",
                    "(b) Potential exposure hotspots")
ref <- priority_row(low_displacement, "(c) Suitability and displacement",
                    "(d) Potential climatic refugia")
panel_theme <- theme(text = element_text(family = "Arial", colour = "black"),
        plot.title = element_text(size = 8.5, face = "bold"),
        axis.text = element_text(size = 6.5, colour = "black"),
        legend.text = element_text(size = 6.5), legend.title = element_text(size = 7))
figure <- wrap_plots(lapply(c(hot, ref), function(p) p + panel_theme), ncol = 2)
file <- file.path("vignettes", "figures", "anchovy-climniche-priority")
ggsave(paste0(file, ".png"), figure, width = 183, height = 142, units = "mm",
       dpi = 600, bg = "white", device = ragg::agg_png)
ggsave(paste0(file, ".pdf"), figure, width = 183, height = 142, units = "mm", device = cairo_pdf)
