tad_like_input <- function(path) file.path("data", path)
tad_like_output <- function(path) {
  value <- file.path("results", path)
  dir.create(if (grepl("/$", path)) value else dirname(value), recursive = TRUE, showWarnings = FALSE)
  value
}
tad_like_load_dps <- function() {
  source("01_DPS_domain_identification/lib/domain_features.R", local = .GlobalEnv)
  source("01_DPS_domain_identification/lib/dps_domains.R", local = .GlobalEnv)
}
