make_analysis_figures <- function(
    output_root = "output",
    figure_dir = file.path("output", "figures")) {
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  primary_path <- file.path(output_root, "primary", "primary_results.csv")
  phase_path <- file.path(output_root, "secondary", "phase_results.csv")
  distance_path <- file.path(output_root, "distance", "distance_results.csv")

  if (file.exists(primary_path)) {
    primary <- data.table::fread(primary_path)
    primary <- primary[status == "completed" & is.finite(ratio)]
    primary[, species := factor(species, levels = rev(unique(species[order(ratio)])))]
    plot <- ggplot2::ggplot(
      primary,
      ggplot2::aes(
        x = ratio,
        y = species,
        xmin = ratio_conf_low,
        xmax = ratio_conf_high,
        colour = outcome,
        shape = bh_significant
      )
    ) +
      ggplot2::geom_vline(xintercept = 1, colour = "grey55", linetype = 2) +
      ggplot2::geom_errorbarh(height = 0) +
      ggplot2::geom_point(size = 2) +
      ggplot2::scale_x_log10() +
      ggplot2::facet_wrap(~outcome, scales = "free_y") +
      ggplot2::labs(
        x = "Active (days 0–14) versus pre-onset (days −14 to −1) ratio",
        y = NULL,
        colour = NULL,
        shape = "BH significant"
      ) +
      ggplot2::theme_bw(base_size = 10) +
      ggplot2::theme(legend.position = "bottom")
    ggplot2::ggsave(
      file.path(figure_dir, "primary_forest_plot.png"),
      plot,
      width = 9,
      height = 11,
      dpi = 300
    )
  }

  if (file.exists(phase_path)) {
    phase <- data.table::fread(phase_path)
    phase <- phase[status == "completed" & is.finite(ratio)]
    phase[, significant := q_value < 0.05]
    plot <- ggplot2::ggplot(
      phase,
      ggplot2::aes(x = phase, y = ratio, group = species, colour = significant)
    ) +
      ggplot2::geom_hline(yintercept = 1, colour = "grey55", linetype = 2) +
      ggplot2::geom_line(alpha = 0.25) +
      ggplot2::geom_point(size = 1.2) +
      ggplot2::scale_y_log10() +
      ggplot2::facet_wrap(~outcome) +
      ggplot2::labs(
        x = "Post-onset phase",
        y = "Phase versus days −14 to −1 ratio",
        colour = "BH significant"
      ) +
      ggplot2::theme_bw(base_size = 10) +
      ggplot2::theme(legend.position = "bottom")
    ggplot2::ggsave(
      file.path(figure_dir, "phase_profiles.png"),
      plot,
      width = 8,
      height = 5,
      dpi = 300
    )
  }

  if (file.exists(distance_path)) {
    distance <- data.table::fread(distance_path)
    distance <- distance[
      status == "completed" & period %in% c("spawn_start", "active_0_14") &
        is.finite(ratio)
    ]
    lookup <- distance_bands()
    distance[, band_label := factor(band_label, levels = lookup$label)]
    plot <- ggplot2::ggplot(
      distance,
      ggplot2::aes(
        x = band_label,
        y = ratio,
        ymin = ratio_conf_low,
        ymax = ratio_conf_high,
        colour = period,
        group = period
      )
    ) +
      ggplot2::geom_hline(yintercept = 1, colour = "grey55", linetype = 2) +
      ggplot2::geom_errorbar(width = 0) +
      ggplot2::geom_line() +
      ggplot2::geom_point() +
      ggplot2::scale_y_log10() +
      ggplot2::facet_grid(outcome ~ species, scales = "free_y") +
      ggplot2::labs(
        x = "Distance from recorded spawn point",
        y = "Within-band ratio versus days −28 to −15",
        colour = "Period"
      ) +
      ggplot2::theme_bw(base_size = 9) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
        legend.position = "bottom"
      )
    ggplot2::ggsave(
      file.path(figure_dir, "distance_case_study.png"),
      plot,
      width = 11,
      height = 7,
      dpi = 300
    )
  }
  invisible(figure_dir)
}
