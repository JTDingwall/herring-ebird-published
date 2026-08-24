distance_bands <- function() {
  data.frame(
    band = paste0("band_", seq(0, 24, 2), "_", seq(2, 26, 2)),
    label = paste0(seq(0, 24, 2), "–<", seq(2, 26, 2), " km"),
    stringsAsFactors = FALSE
  )
}

distance_exposure_terms <- function() {
  as.vector(outer(
    distance_bands()$band,
    c("baseline", "early_pre", "immediate_pre", "spawn_start", "early_egg",
      "late_egg"),
    function(b, p) paste("distance", b, p, sep = "_")
  ))
}

distance_contrasts <- function(band) {
  term <- function(period) paste("distance", band, period, sep = "_")
  baseline <- term("baseline")
  list(
    early_pre = stats::setNames(c(1, -1), c(term("early_pre"), baseline)),
    immediate_pre = stats::setNames(c(1, -1), c(term("immediate_pre"), baseline)),
    spawn_start = stats::setNames(c(1, -1), c(term("spawn_start"), baseline)),
    early_egg = stats::setNames(c(1, -1), c(term("early_egg"), baseline)),
    late_egg = stats::setNames(c(1, -1), c(term("late_egg"), baseline)),
    active_0_14 = stats::setNames(
      c(4 / 15, 11 / 15, -1),
      c(term("spawn_start"), term("early_egg"), baseline)
    )
  )
}

fit_one_distance_model <- function(data, outcome) {
  formula <- stats::as.formula(paste(
    if (outcome == "reporting") "reporting" else "log_positive_count",
    "~", paste(c(distance_exposure_terms(), analysis_covariates()),
                collapse = " + "),
    "+ (1 | event_block) + (1 | observer_cluster) + (1 | location_cluster)"
  ))
  if (outcome == "reporting") {
    model_data <- data[!is.na(reporting)]
    fit <- lme4::glmer(
      formula,
      data = model_data,
      family = stats::binomial(),
      control = lme4::glmerControl(
        optimizer = "bobyqa", optCtrl = list(maxfun = 300000)
      )
    )
    extractor <- extract_wald_contrast
  } else {
    model_data <- data[is.finite(log_positive_count)]
    fit <- lmerTest::lmer(formula, data = model_data, REML = TRUE)
    extractor <- extract_lmer_contrast
  }
  lookup <- distance_bands()
  result <- data.table::rbindlist(lapply(seq_len(nrow(lookup)), function(i) {
    band <- lookup$band[[i]]
    contrasts <- distance_contrasts(band)
    data.table::rbindlist(lapply(names(contrasts), function(period) {
      x <- extractor(fit, contrasts[[period]])
      if (is.null(x)) return(NULL)
      x$band <- band
      x$band_label <- lookup$label[[i]]
      x$period <- period
      x
    }), fill = TRUE)
  }), fill = TRUE)
  status <- model_status(fit)
  result$n <- nrow(model_data)
  result$converged <- status$converged
  result$singular <- status$singular
  result$message <- status$message
  result
}

fit_distance_case_study <- function(
    derived_dir = file.path("data", "derived"),
    output_dir = file.path("output", "distance"),
    focal_species = c("Bald Eagle", "Glaucous-winged Gull")) {
  frame <- data.table::as.data.table(
    readRDS(file.path(derived_dir, "distance_analysis_frame.rds"))
  )
  detections <- data.table::as.data.table(
    readRDS(file.path(derived_dir, "detections.rds"))
  )
  results <- data.table::rbindlist(lapply(focal_species, function(taxon) {
    data <- species_outcome_data(frame, detections, taxon)
    data.table::rbindlist(lapply(c("reporting", "positive_count"), function(outcome) {
      fit <- try(fit_one_distance_model(data, outcome), silent = TRUE)
      if (inherits(fit, "try-error")) {
        return(data.table::data.table(
          species = taxon,
          outcome = outcome,
          band = NA_character_,
          band_label = NA_character_,
          period = NA_character_,
          estimate = NA_real_,
          standard_error = NA_real_,
          conf_low = NA_real_,
          conf_high = NA_real_,
          p_value = NA_real_,
          status = "not_estimable",
          message = substr(as.character(fit), 1L, 500L)
        ))
      }
      fit$species <- taxon
      fit$outcome <- outcome
      fit$status <- if (isTRUE(fit$converged[[1L]])) {
        "completed"
      } else {
        "not_converged"
      }
      fit
    }), fill = TRUE)
  }), fill = TRUE)
  results[, family_p := data.table::fifelse(
    status == "completed" & is.finite(p_value), p_value, 1
  )]
  results[, q_value := stats::p.adjust(family_p, "BH"),
          by = .(species, outcome, period)]
  results[, `:=`(
    event_anchor = "first_recorded_start_date",
    ratio = exp(estimate),
    ratio_conf_low = exp(conf_low),
    ratio_conf_high = exp(conf_high),
    bh_significant = q_value < 0.05 & status == "completed"
  )]
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(results, file.path(output_dir, "distance_results.csv"))
  invisible(results)
}
