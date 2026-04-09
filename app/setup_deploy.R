# ==============================================================================
# Prepare app/ directory for deployment
# ==============================================================================
# Run this once from the project root before deploying:
#   source("app/setup_deploy.R")
#
# Copies required data files into app/data/ so the app is self-contained.
# Then deploy with:
#   rsconnect::deployApp("app", appName = "mesoamerican-isoscape")
# ==============================================================================

library(here)

app_data <- here("app", "data")
dir.create(app_data, showWarnings = FALSE)

files <- list(
  c(here("outputs/models/bart_final.rds"),    file.path(app_data, "bart_final.rds")),
  c(here("data/derived/mexico_predictors.rds"), file.path(app_data, "mexico_predictors.rds")),
  c(here("data/derived/predictions.rds"),       file.path(app_data, "predictions.rds"))
)

for (f in files) {
  if (file.exists(f[2])) {
    message("Already exists: ", basename(f[2]))
  } else {
    message("Copying: ", basename(f[1]), " (", round(file.size(f[1]) / 1e6, 1), " MB)")
    file.copy(f[1], f[2])
  }
}

total_mb <- sum(file.size(list.files(app_data, full.names = TRUE))) / 1e6
message("\napp/data/ total: ", round(total_mb, 1), " MB")
message("\nReady to deploy:")
message('  rsconnect::deployApp("app", appName = "mesoamerican-isoscape")')
