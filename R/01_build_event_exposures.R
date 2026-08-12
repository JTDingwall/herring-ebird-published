required_columns <- function(x, columns, label) {
  missing <- setdiff(columns, names(x))
  if (length(missing)) {
    stop(label, " is missing: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

assert_unique <- function(x, columns, label) {
  if (anyDuplicated(x[, ..columns])) {
    stop(label, " does not have a unique ", paste(columns, collapse = " + "),
         " key", call. = FALSE)
  }
  invisible(TRUE)
}

event_period <- function(day, phase_specific = FALSE) {
  out <- rep(NA_character_, length(day))
  out[day >= -28 & day <= -15] <- "baseline"
  out[day >= -14 & day <= -8] <- "early_pre"
  out[day >= -7 & day <= -1] <- "immediate_pre"
  out[day >= 0 & day <= 3] <- "spawn_start"
  if (phase_specific) {
    out[day >= 4 & day <= 7] <- "egg_4_7"
    out[day >= 8 & day <= 14] <- "egg_8_14"
  } else {
    out[day >= 4 & day <= 14] <- "early_egg"
  }
  out[day >= 15 & day <= 28] <- "late_egg"
  out
}

period_exposures <- function(links, phase_specific = FALSE,
                             prefix = "exposure") {
  x <- data.table::copy(links)
  x[, period := event_period(event_day, phase_specific)]
  x[, zone := data.table::fifelse(distance_km < 5, "near", "reference")]
  x <- x[!is.na(period) & distance_km <= 20]
  x[, term := paste(prefix, zone, period, sep = "_")]
  wide <- data.table::dcast(
    x[, .N, by = .(checklist_id, term)],
    checklist_id ~ term,
    value.var = "N",
    fill = 0L
  )
  expected_periods <- if (phase_specific) {
    c("baseline", "early_pre", "immediate_pre", "spawn_start", "egg_4_7",
      "egg_8_14", "late_egg")
  } else {
    c("baseline", "early_pre", "immediate_pre", "spawn_start", "early_egg",
      "late_egg")
  }
  expected <- as.vector(outer(
    c("near", "reference"), expected_periods,
    function(z, p) paste(prefix, z, p, sep = "_")
  ))
  for (column in setdiff(expected, names(wide))) wide[, (column) := 0L]
  data.table::setcolorder(wide, c("checklist_id", expected))
  wide[]
}

distance_band_exposures <- function(links) {
  x <- data.table::copy(links)[distance_km <= 26]
  breaks <- seq(0, 26, by = 2)
  labels <- paste0("band_", head(breaks, -1), "_", tail(breaks, -1))
  x[, band := cut(
    distance_km,
    breaks = breaks,
    labels = labels,
    right = FALSE,
    include.lowest = TRUE
  )]
  x[distance_km == 26, band := labels[[length(labels)]]]
  x[, period := event_period(distance_event_day, phase_specific = FALSE)]
  x <- x[!is.na(period) & !is.na(band)]
  x[, term := paste("distance", band, period, sep = "_")]
  wide <- data.table::dcast(
    x[, .N, by = .(checklist_id, term)],
    checklist_id ~ term,
    value.var = "N",
    fill = 0L
  )
  expected <- as.vector(outer(
    labels,
    c("baseline", "early_pre", "immediate_pre", "spawn_start", "early_egg",
      "late_egg"),
    function(b, p) paste("distance", b, p, sep = "_")
  ))
  for (column in setdiff(expected, names(wide))) wide[, (column) := 0L]
  data.table::setcolorder(wide, c("checklist_id", expected))
  wide[]
}

build_event_blocks <- function(primary_links, event_ids) {
  pairs <- primary_links[, {
    ids <- sort(unique(event_id))
    if (length(ids) < 2L) {
      list(from = character(), to = character())
    } else {
      z <- utils::combn(ids, 2L)
      list(from = z[1, ], to = z[2, ])
    }
  }, by = checklist_id][, .(from, to)]
  graph <- igraph::graph_from_data_frame(
    unique(pairs),
    directed = FALSE,
    vertices = data.frame(name = sort(unique(event_ids)))
  )
  membership <- igraph::components(graph)$membership
  data.table::data.table(
    event_id = names(membership),
    event_block = sprintf("block_%03d", unname(membership))
  )
}

build_event_exposures <- function(
    private_dir = file.path("data", "private"),
    derived_dir = file.path("data", "derived")) {
  paths <- file.path(
    private_dir,
    c("checklists.rds", "detections.rds", "herring_events.rds",
      "species_registry.rds")
  )
  if (any(!file.exists(paths))) {
    stop("Missing private input(s): ",
         paste(basename(paths[!file.exists(paths)]), collapse = ", "),
         call. = FALSE)
  }

  checklists <- data.table::as.data.table(readRDS(paths[[1L]]))
  detections <- data.table::as.data.table(readRDS(paths[[2L]]))
  events <- data.table::as.data.table(readRDS(paths[[3L]]))
  species <- data.table::as.data.table(readRDS(paths[[4L]]))

  required_columns(
    checklists,
    c("checklist_id", "checklist_date", "latitude", "longitude",
      "complete_checklist", "protocol", "duration_minutes",
      "effort_distance_km", "observer_count", "observer_cluster",
      "location_cluster", "minutes_after_sunrise"),
    "checklists.rds"
  )
  required_columns(detections, c("checklist_id", "species", "count_raw"),
                   "detections.rds")
  required_columns(
    events,
    c("event_id", "start_date", "end_date", "latitude", "longitude",
      "spawn_index"),
    "herring_events.rds"
  )
  required_columns(species, "species", "species_registry.rds")
  assert_unique(checklists, "checklist_id", "checklists.rds")
  assert_unique(detections, c("checklist_id", "species"), "detections.rds")
  assert_unique(events, "event_id", "herring_events.rds")
  assert_unique(species, "species", "species_registry.rds")
  if (nrow(species) != 49L) {
    stop("species_registry.rds must contain the fixed 49-species family",
         call. = FALSE)
  }

  checklists[, checklist_date := as.Date(checklist_date)]
  checklists[, checklist_year := as.integer(format(checklist_date, "%Y"))]
  checklists <- checklists[
    complete_checklist %in% TRUE &
      checklist_year >= 2005L & checklist_year <= 2025L &
      protocol %in% c("Stationary", "Traveling", "Travelling") &
      duration_minutes >= 5 & duration_minutes <= 300 &
      effort_distance_km >= 0 & effort_distance_km <= 5 &
      observer_count >= 1 & observer_count <= 10
  ]
  if (!nrow(checklists)) stop("No eligible checklists remain", call. = FALSE)

  events[, start_date := as.Date(start_date)]
  events[, end_date := as.Date(end_date)]
  events <- events[!is.na(start_date)]
  events[, distance_anchor := as.Date(data.table::fifelse(
    !is.na(end_date),
    floor((as.numeric(start_date) + as.numeric(end_date)) / 2),
    as.numeric(start_date)
  ), origin = "1970-01-01")]

  checklist_sf <- sf::st_as_sf(
    checklists,
    coords = c("longitude", "latitude"),
    crs = 4326,
    remove = FALSE
  )
  event_sf <- sf::st_as_sf(
    events,
    coords = c("longitude", "latitude"),
    crs = 4326,
    remove = FALSE
  )
  checklist_sf <- sf::st_transform(checklist_sf, 3005)
  event_sf <- sf::st_transform(event_sf, 3005)
  candidates <- sf::st_is_within_distance(checklist_sf, event_sf, dist = 26000)
  links <- data.table::rbindlist(lapply(seq_along(candidates), function(i) {
    j <- candidates[[i]]
    if (!length(j)) return(NULL)
    distance <- as.numeric(sf::st_distance(
      checklist_sf[i, ], event_sf[j, ], by_element = FALSE
    )[1, ]) / 1000
    data.table::data.table(
      checklist_id = checklists$checklist_id[[i]],
      event_id = events$event_id[j],
      distance_km = distance,
      event_day = as.integer(checklists$checklist_date[[i]] - events$start_date[j]),
      distance_event_day = as.integer(
        checklists$checklist_date[[i]] - events$distance_anchor[j]
      )
    )
  }))
  links <- links[
    (event_day >= -28 & event_day <= 28 & distance_km <= 20) |
      (distance_event_day >= -28 & distance_event_day <= 28 & distance_km <= 26)
  ]
  assert_unique(links, c("checklist_id", "event_id"), "event links")

  primary_links <- links[event_day >= -28 & event_day <= 28 & distance_km <= 20]
  if (!nrow(primary_links)) stop("No primary event links were constructed", call. = FALSE)
  blocks <- build_event_blocks(primary_links, unique(primary_links$event_id))
  primary_links <- merge(primary_links, blocks, by = "event_id", all.x = TRUE)
  checklist_blocks <- unique(primary_links[, .(checklist_id, event_block)])
  if (anyDuplicated(checklist_blocks$checklist_id)) {
    stop("A checklist was assigned to more than one connected event block",
         call. = FALSE)
  }

  distance_links <- links[
    distance_event_day >= -28 & distance_event_day <= 28 & distance_km <= 26
  ]
  distance_blocks <- build_event_blocks(
    distance_links,
    unique(distance_links$event_id)
  )
  distance_links <- merge(distance_links, distance_blocks, by = "event_id",
                          all.x = TRUE)
  distance_checklist_blocks <- unique(
    distance_links[, .(checklist_id, event_block)]
  )
  if (anyDuplicated(distance_checklist_blocks$checklist_id)) {
    stop("A distance-analysis checklist has multiple event blocks",
         call. = FALSE)
  }

  primary <- period_exposures(primary_links, phase_specific = FALSE)
  phase <- period_exposures(
    primary_links,
    phase_specific = TRUE,
    prefix = "phase_exposure"
  )
  distance <- distance_band_exposures(distance_links)
  frame <- Reduce(
    function(x, y) merge(x, y, by = "checklist_id", all.x = TRUE),
    list(
      checklists[checklist_id %in% primary_links$checklist_id],
      checklist_blocks,
      primary,
      phase
    )
  )
  distance_frame <- Reduce(
    function(x, y) merge(x, y, by = "checklist_id", all.x = TRUE),
    list(
      checklists[checklist_id %in% distance_links$checklist_id],
      distance_checklist_blocks,
      distance
    )
  )
  exposure_columns <- grep("^(exposure|phase_exposure|distance)_", names(frame),
                           value = TRUE)
  for (column in exposure_columns) frame[is.na(get(column)), (column) := 0L]
  distance_columns <- grep("^distance_", names(distance_frame), value = TRUE)
  for (column in distance_columns) {
    distance_frame[is.na(get(column)), (column) := 0L]
  }
  add_covariates <- function(x) {
    x[, `:=`(
      log_duration = log(duration_minutes),
      log_effort_distance = log1p(effort_distance_km),
      protocol = factor(protocol),
      day_of_year = as.integer(format(checklist_date, "%j"))
    )]
    for (harmonic in 1:2) {
      x[, (paste0("season_sin", harmonic)) :=
          sin(2 * pi * harmonic * day_of_year / 365.25)]
      x[, (paste0("season_cos", harmonic)) :=
          cos(2 * pi * harmonic * day_of_year / 365.25)]
    }
    x
  }
  frame <- add_covariates(frame)
  distance_frame <- add_covariates(distance_frame)

  primary_score <- function(zone) {
    (4 / 15) * frame[[paste0("exposure_", zone, "_spawn_start")]] +
      (11 / 15) * frame[[paste0("exposure_", zone, "_early_egg")]] -
      0.5 * frame[[paste0("exposure_", zone, "_early_pre")]] -
      0.5 * frame[[paste0("exposure_", zone, "_immediate_pre")]]
  }
  frame[, block_contrast_score := primary_score("near") - primary_score("reference")]

  analysis_ids <- union(frame$checklist_id, distance_frame$checklist_id)
  detections <- detections[
    checklist_id %in% analysis_ids & species %in% species$species
  ]
  assert_unique(detections, c("checklist_id", "species"), "filtered detections")
  dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(frame, file.path(derived_dir, "analysis_frame.rds"), compress = "xz")
  saveRDS(
    distance_frame,
    file.path(derived_dir, "distance_analysis_frame.rds"),
    compress = "xz"
  )
  saveRDS(detections, file.path(derived_dir, "detections.rds"), compress = "xz")
  saveRDS(species, file.path(derived_dir, "species_registry.rds"), compress = "xz")
  invisible(list(
    frame = frame,
    distance_frame = distance_frame,
    detections = detections,
    species = species
  ))
}
