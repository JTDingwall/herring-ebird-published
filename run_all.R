required <- c(
  "data.table", "sf", "igraph", "lme4", "lmerTest", "pbkrtest",
  "glmmTMB", "ggplot2"
)
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  stop("Install required packages: ", paste(missing, collapse = ", "), call. = FALSE)
}

dir.create(file.path("data", "derived"), recursive = TRUE, showWarnings = FALSE)
dir.create("output", recursive = TRUE, showWarnings = FALSE)

source(file.path("R", "01_build_event_exposures.R"), local = FALSE)
source(file.path("R", "02_fit_primary_models.R"), local = FALSE)
source(file.path("R", "03_secondary_analyses.R"), local = FALSE)
source(file.path("R", "04_distance_case_study.R"), local = FALSE)
source(file.path("R", "05_make_figures.R"), local = FALSE)

build_event_exposures()
fit_primary_models()
run_secondary_analyses()
fit_distance_case_study()
make_analysis_figures()
