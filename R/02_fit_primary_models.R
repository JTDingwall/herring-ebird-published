analysis_covariates <- function() {
  c(
    "factor(checklist_year)", "protocol", "log_duration",
    "log_effort_distance", "observer_count", "minutes_after_sunrise",
    "season_sin1", "season_cos1", "season_sin2", "season_cos2"
  )
}

primary_exposure_terms <- function() {
  as.vector(outer(
    c("near", "reference"),
    c("baseline", "early_pre", "immediate_pre", "spawn_start", "early_egg",
      "late_egg"),
    function(z, p) paste("exposure", z, p, sep = "_")
  ))
}

species_outcome_data <- function(frame, detections, species_name) {
  d <- detections[species == species_name]
  match_index <- match(frame$checklist_id, d$checklist_id)
  raw <- rep(NA_character_, nrow(frame))
  present <- !is.na(match_index)
  raw[present] <- as.character(d$count_raw[match_index[present]])
  numeric_count <- suppressWarnings(as.numeric(raw))
  numeric_count[!is.finite(numeric_count) | numeric_count <= 0] <- NA_real_
  out <- data.table::copy(frame)
  out[, `:=`(
    reporting = as.integer(present),
    positive_count = numeric_count,
    log_positive_count = log(numeric_count)
  )]
  out
}

primary_contrast_weights <- function() {
  c(
    exposure_near_spawn_start = 4 / 15,
    exposure_near_early_egg = 11 / 15,
    exposure_reference_spawn_start = -4 / 15,
    exposure_reference_early_egg = -11 / 15,
    exposure_near_early_pre = -0.5,
    exposure_near_immediate_pre = -0.5,
    exposure_reference_early_pre = 0.5,
    exposure_reference_immediate_pre = 0.5
  )
}

linear_contrast_vector <- function(coefficient_names, weights) {
  out <- stats::setNames(rep(0, length(coefficient_names)), coefficient_names)
  if (!all(names(weights) %in% coefficient_names)) return(NULL)
  out[names(weights)] <- weights
  out
}

model_status <- function(fit) {
  messages <- fit@optinfo$conv$lme4$messages
  converged <- is.null(messages)
  singular <- lme4::isSingular(fit, tol = 1e-4)
  list(
    converged = converged,
    singular = singular,
    message = if (is.null(messages)) "" else paste(messages, collapse = "; ")
  )
}

extract_wald_contrast <- function(fit, weights) {
  beta <- lme4::fixef(fit)
  L <- linear_contrast_vector(names(beta), weights)
  if (is.null(L)) return(NULL)
  variance <- drop(t(L) %*% stats::vcov(fit) %*% L)
  if (!is.finite(variance) || variance < 0) return(NULL)
  estimate <- sum(L * beta)
  se <- sqrt(variance)
  z <- estimate / se
  data.frame(
    estimate = estimate,
    standard_error = se,
    degrees_freedom = Inf,
    conf_low = estimate - stats::qnorm(0.975) * se,
    conf_high = estimate + stats::qnorm(0.975) * se,
    p_value = 2 * stats::pnorm(-abs(z)),
    uncertainty = "model-based Wald",
    stringsAsFactors = FALSE
  )
}

extract_lmer_contrast <- function(fit, weights) {
  beta <- lme4::fixef(fit)
  L <- linear_contrast_vector(names(beta), weights)
  if (is.null(L)) return(NULL)
  methods <- c("Kenward-Roger", "Satterthwaite")
  result <- NULL
  used <- NA_character_
  for (method in methods) {
    candidate <- try(lmerTest::contest1D(fit, L, ddf = method), silent = TRUE)
    if (!inherits(candidate, "try-error")) {
      result <- candidate
      used <- method
      break
    }
  }
  if (is.null(result)) return(NULL)
  p_column <- grep("^Pr", names(result), value = TRUE)[1L]
  estimate <- as.numeric(result[["Estimate"]][[1L]])
  se <- as.numeric(result[["Std. Error"]][[1L]])
  df <- as.numeric(result[["df"]][[1L]])
  critical <- stats::qt(0.975, df = df)
  data.frame(
    estimate = estimate,
    standard_error = se,
    degrees_freedom = df,
    conf_low = estimate - critical * se,
    conf_high = estimate + critical * se,
    p_value = as.numeric(result[[p_column]][[1L]]),
    uncertainty = used,
    stringsAsFactors = FALSE
  )
}

fit_one_primary_model <- function(data, outcome) {
  exposure <- primary_exposure_terms()
  random <- "(1 | observer_cluster) + (1 | location_cluster) + (1 + block_contrast_score | event_block)"
  if (outcome == "reporting") {
    response <- "reporting"
    model_data <- data[!is.na(reporting)]
    formula <- stats::as.formula(paste(
      response, "~", paste(c(exposure, analysis_covariates()), collapse = " + "),
      "+", random
    ))
    fit <- lme4::glmer(
      formula,
      data = model_data,
      family = stats::binomial(),
      control = lme4::glmerControl(
        optimizer = "bobyqa",
        optCtrl = list(maxfun = 200000)
      )
    )
    contrast <- extract_wald_contrast(fit, primary_contrast_weights())
  } else {
    response <- "log_positive_count"
    model_data <- data[is.finite(log_positive_count)]
    formula <- stats::as.formula(paste(
      response, "~", paste(c(exposure, analysis_covariates()), collapse = " + "),
      "+", random
    ))
    fit <- lmerTest::lmer(formula, data = model_data, REML = TRUE)
    contrast <- extract_lmer_contrast(fit, primary_contrast_weights())
  }
  if (is.null(contrast)) stop("Primary contrast is not estimable", call. = FALSE)
  status <- model_status(fit)
  contrast$n <- nrow(model_data)
  contrast$converged <- status$converged
  contrast$singular <- status$singular
  contrast$message <- status$message
  contrast
}

fit_primary_models <- function(
    derived_dir = file.path("data", "derived"),
    output_dir = file.path("output", "primary")) {
  frame <- data.table::as.data.table(
    readRDS(file.path(derived_dir, "analysis_frame.rds"))
  )
  detections <- data.table::as.data.table(
    readRDS(file.path(derived_dir, "detections.rds"))
  )
  registry <- data.table::as.data.table(
    readRDS(file.path(derived_dir, "species_registry.rds"))
  )
  if (nrow(registry) != 49L) stop("Fixed species family must contain 49 rows")

  results <- data.table::rbindlist(lapply(registry$species, function(taxon) {
    data <- species_outcome_data(frame, detections, taxon)
    data.table::rbindlist(lapply(c("reporting", "positive_count"), function(outcome) {
      fit <- try(fit_one_primary_model(data, outcome), silent = TRUE)
      if (inherits(fit, "try-error")) {
        return(data.table::data.table(
          species = taxon,
          outcome = outcome,
          estimate = NA_real_,
          standard_error = NA_real_,
          degrees_freedom = NA_real_,
          conf_low = NA_real_,
          conf_high = NA_real_,
          p_value = NA_real_,
          uncertainty = NA_character_,
          n = NA_integer_,
          converged = FALSE,
          singular = NA,
          message = substr(as.character(fit), 1L, 500L),
          status = "not_estimable"
        ))
      }
      fit$species <- taxon
      fit$outcome <- outcome
      fit$status <- if (isTRUE(fit$converged)) "completed" else "not_converged"
      data.table::as.data.table(fit)
    }), fill = TRUE)
  }), fill = TRUE)

  results[, family_p := data.table::fifelse(
    status == "completed" & is.finite(p_value), p_value, 1
  )]
  results[, q_value := stats::p.adjust(family_p, method = "BH"), by = outcome]
  results[, `:=`(
    ratio = exp(estimate),
    ratio_conf_low = exp(conf_low),
    ratio_conf_high = exp(conf_high),
    bh_significant = q_value < 0.05 & status == "completed"
  )]
  data.table::setcolorder(
    results,
    c("species", "outcome", "estimate", "standard_error", "conf_low",
      "conf_high", "ratio", "ratio_conf_low", "ratio_conf_high", "p_value",
      "q_value", "bh_significant", "n", "uncertainty", "status", "converged",
      "singular", "message", "degrees_freedom", "family_p")
  )
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(results, file.path(output_dir, "primary_results.csv"))
  invisible(results)
}
