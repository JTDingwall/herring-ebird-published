phase_exposure_terms <- function() {
  as.vector(outer(
    c("near", "reference"),
    c("baseline", "early_pre", "immediate_pre", "spawn_start", "egg_4_7",
      "egg_8_14", "late_egg"),
    function(z, p) paste("phase_exposure", z, p, sep = "_")
  ))
}

phase_contrast_weights <- function(phase) {
  c(
    stats::setNames(1, paste0("phase_exposure_near_", phase)),
    stats::setNames(-1, paste0("phase_exposure_reference_", phase)),
    phase_exposure_near_early_pre = -0.5,
    phase_exposure_near_immediate_pre = -0.5,
    phase_exposure_reference_early_pre = 0.5,
    phase_exposure_reference_immediate_pre = 0.5
  )
}

fit_phase_model <- function(data, outcome, phase) {
  weights <- phase_contrast_weights(phase)
  phase_score <- rep(0, nrow(data))
  for (name in names(weights)) {
    phase_score <- phase_score + data[[name]] * weights[[name]]
  }
  data[, phase_score__ := phase_score]
  random <- "(1 | observer_cluster) + (1 | location_cluster) + (1 + phase_score__ | event_block)"
  formula <- stats::as.formula(paste(
    if (outcome == "reporting") "reporting" else "log_positive_count",
    "~", paste(c(phase_exposure_terms(), analysis_covariates()), collapse = " + "),
    "+", random
  ))
  if (outcome == "reporting") {
    model_data <- data[!is.na(reporting)]
    fit <- lme4::glmer(
      formula,
      data = model_data,
      family = stats::binomial(),
      control = lme4::glmerControl(
        optimizer = "bobyqa", optCtrl = list(maxfun = 200000)
      )
    )
    result <- extract_wald_contrast(fit, weights)
  } else {
    model_data <- data[is.finite(log_positive_count)]
    fit <- lmerTest::lmer(formula, data = model_data, REML = TRUE)
    result <- extract_lmer_contrast(fit, weights)
  }
  if (is.null(result)) stop("Phase contrast is not estimable", call. = FALSE)
  status <- model_status(fit)
  result$n <- nrow(model_data)
  result$converged <- status$converged
  result$singular <- status$singular
  result
}

fit_pretrend_model <- function(data, outcome) {
  exposure <- primary_exposure_terms()
  formula <- stats::as.formula(paste(
    if (outcome == "reporting") "reporting" else "log_positive_count",
    "~", paste(c(exposure, analysis_covariates()), collapse = " + "),
    "+ (1 | observer_cluster) + (1 | location_cluster) +",
    "(1 + block_contrast_score | event_block)"
  ))
  if (outcome == "reporting") {
    model_data <- data[!is.na(reporting)]
    fit <- lme4::glmer(
      formula, data = model_data, family = stats::binomial(),
      control = lme4::glmerControl(
        optimizer = "bobyqa", optCtrl = list(maxfun = 200000)
      )
    )
    extractor <- extract_wald_contrast
  } else {
    model_data <- data[is.finite(log_positive_count)]
    fit <- lmerTest::lmer(formula, data = model_data, REML = TRUE)
    extractor <- extract_lmer_contrast
  }
  contrasts <- list(
    early_pre_vs_baseline = c(
      exposure_near_early_pre = 1,
      exposure_reference_early_pre = -1,
      exposure_near_baseline = -1,
      exposure_reference_baseline = 1
    ),
    immediate_pre_vs_baseline = c(
      exposure_near_immediate_pre = 1,
      exposure_reference_immediate_pre = -1,
      exposure_near_baseline = -1,
      exposure_reference_baseline = 1
    ),
    immediate_vs_early_pre = c(
      exposure_near_immediate_pre = 1,
      exposure_reference_immediate_pre = -1,
      exposure_near_early_pre = -1,
      exposure_reference_early_pre = 1
    )
  )
  data.table::rbindlist(lapply(names(contrasts), function(name) {
    result <- extractor(fit, contrasts[[name]])
    if (is.null(result)) return(NULL)
    result$contrast <- name
    result$n <- nrow(model_data)
    result
  }), fill = TRUE)
}

fit_observation_process <- function(frame, outcome) {
  response <- switch(
    outcome,
    duration = "log_duration",
    distance = "log_effort_distance",
    observers = "observer_count"
  )
  covariates <- setdiff(
    analysis_covariates(),
    switch(
      outcome,
      duration = "log_duration",
      distance = "log_effort_distance",
      observers = "observer_count"
    )
  )
  formula <- stats::as.formula(paste(
    response, "~", paste(c(primary_exposure_terms(), covariates), collapse = " + "),
    "+ (1 | observer_cluster) + (1 | location_cluster) +",
    "(1 + block_contrast_score | event_block)"
  ))
  fit <- lmerTest::lmer(formula, data = frame, REML = TRUE)
  result <- extract_lmer_contrast(fit, primary_contrast_weights())
  if (is.null(result)) stop("Observation-process contrast is not estimable")
  result$outcome <- outcome
  result$n <- nrow(frame)
  result
}

fit_zt_nb_sensitivity <- function(data) {
  model_data <- data[is.finite(positive_count) & positive_count > 0]
  formula <- stats::as.formula(paste(
    "positive_count ~",
    paste(c(primary_exposure_terms(), analysis_covariates()), collapse = " + "),
    "+ (1 | observer_cluster) + (1 | location_cluster) +",
    "(1 + block_contrast_score | event_block)"
  ))
  fit <- glmmTMB::glmmTMB(
    formula,
    data = model_data,
    family = glmmTMB::truncated_nbinom2(link = "log")
  )
  beta <- glmmTMB::fixef(fit)$cond
  L <- linear_contrast_vector(names(beta), primary_contrast_weights())
  if (is.null(L)) stop("ZTNB contrast is not estimable", call. = FALSE)
  covariance <- stats::vcov(fit)$cond
  variance <- drop(t(L) %*% covariance %*% L)
  estimate <- sum(L * beta)
  se <- sqrt(variance)
  data.frame(
    estimate = estimate,
    standard_error = se,
    conf_low = estimate - stats::qnorm(0.975) * se,
    conf_high = estimate + stats::qnorm(0.975) * se,
    p_value = 2 * stats::pnorm(-abs(estimate / se)),
    n = nrow(model_data),
    ratio = exp(estimate),
    ratio_conf_low = exp(estimate - stats::qnorm(0.975) * se),
    ratio_conf_high = exp(estimate + stats::qnorm(0.975) * se),
    stringsAsFactors = FALSE
  )
}

run_secondary_analyses <- function(
    derived_dir = file.path("data", "derived"),
    output_dir = file.path("output", "secondary")) {
  frame <- data.table::as.data.table(
    readRDS(file.path(derived_dir, "analysis_frame.rds"))
  )
  detections <- data.table::as.data.table(
    readRDS(file.path(derived_dir, "detections.rds"))
  )
  registry <- data.table::as.data.table(
    readRDS(file.path(derived_dir, "species_registry.rds"))
  )
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  phases <- c("spawn_start", "egg_4_7", "egg_8_14")
  phase_results <- data.table::rbindlist(lapply(registry$species, function(taxon) {
    data <- species_outcome_data(frame, detections, taxon)
    data.table::rbindlist(lapply(c("reporting", "positive_count"), function(outcome) {
      data.table::rbindlist(lapply(phases, function(phase) {
        fit <- try(fit_phase_model(data, outcome, phase), silent = TRUE)
        if (inherits(fit, "try-error")) {
          return(data.table::data.table(
            species = taxon, outcome = outcome, phase = phase,
            estimate = NA_real_, standard_error = NA_real_, conf_low = NA_real_,
            conf_high = NA_real_, p_value = NA_real_, status = "not_estimable"
          ))
        }
        fit$species <- taxon
        fit$outcome <- outcome
        fit$phase <- phase
        fit$status <- "completed"
        data.table::as.data.table(fit)
      }), fill = TRUE)
    }), fill = TRUE)
  }), fill = TRUE)
  phase_results[, family_p := data.table::fifelse(
    status == "completed" & is.finite(p_value), p_value, 1
  )]
  phase_results[, q_value := stats::p.adjust(family_p, "BH"), by = outcome]
  phase_results[, `:=`(
    ratio = exp(estimate),
    ratio_conf_low = exp(conf_low),
    ratio_conf_high = exp(conf_high)
  )]
  data.table::fwrite(phase_results, file.path(output_dir, "phase_results.csv"))

  pretrend <- data.table::rbindlist(lapply(registry$species, function(taxon) {
    data <- species_outcome_data(frame, detections, taxon)
    data.table::rbindlist(lapply(c("reporting", "positive_count"), function(outcome) {
      fit <- try(fit_pretrend_model(data, outcome), silent = TRUE)
      if (inherits(fit, "try-error")) return(NULL)
      fit$species <- taxon
      fit$outcome <- outcome
      fit
    }), fill = TRUE)
  }), fill = TRUE)
  data.table::fwrite(pretrend, file.path(output_dir, "pretrend_results.csv"))

  observation <- data.table::rbindlist(lapply(
    c("duration", "distance", "observers"),
    function(outcome) data.table::as.data.table(
      fit_observation_process(frame, outcome)
    )
  ), fill = TRUE)
  data.table::fwrite(
    observation,
    file.path(output_dir, "observation_process_results.csv")
  )

  ztnb <- data.table::rbindlist(lapply(registry$species, function(taxon) {
    data <- species_outcome_data(frame, detections, taxon)
    fit <- try(fit_zt_nb_sensitivity(data), silent = TRUE)
    if (inherits(fit, "try-error")) {
      return(data.table::data.table(
        species = taxon, estimate = NA_real_, standard_error = NA_real_,
        conf_low = NA_real_, conf_high = NA_real_, p_value = NA_real_,
        n = NA_integer_, ratio = NA_real_, ratio_conf_low = NA_real_,
        ratio_conf_high = NA_real_, status = "not_estimable"
      ))
    }
    fit$species <- taxon
    fit$status <- "completed"
    data.table::as.data.table(fit)
  }), fill = TRUE)
  ztnb[, family_p := data.table::fifelse(
    status == "completed" & is.finite(p_value), p_value, 1
  )]
  ztnb[, q_value := stats::p.adjust(family_p, "BH")]
  data.table::fwrite(ztnb, file.path(output_dir, "ztnb_results.csv"))
  invisible(list(
    phase = phase_results,
    pretrend = pretrend,
    observation_process = observation,
    ztnb = ztnb
  ))
}
