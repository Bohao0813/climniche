library(climniche)

case <- system.file("extdata", "mediterranean_anchovy", package = "climniche")
table_for <- function(name) read.csv(file.path(case, paste0("anchovy_climniche_", name, ".csv")))
metrics <- table_for("metric_summary")
time <- subset(table_for("time_range_summary"), projection == "ssp245_2050")
ranked <- table_for("priority_summary")
settings <- table_for("fit_settings")
stopifnot(nrow(time) == 1, metrics$n == time$n,
          isTRUE(all.equal(metrics$boundary_distance, time$boundary_distance)),
          isTRUE(all.equal(metrics$tolerance, as.numeric(settings$value[settings$setting == "tolerance"]))),
          ranked$ranked_cells[ranked$exposure_direction == "minimize"] == metrics$n,
          identical(ranked$first_front_cells, c(19L, 30L)))
