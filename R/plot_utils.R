#' [ggplot2::ggplot] Publication Theme
#'
#' Add a sleek publication-style theme to a [ggplot2::ggplot] object.
#'
#' Copied and modified from https://github.com/koundy/ggplot_theme_Publication.
#'
#' @export
publication_theme <- function() {
  viridis_gold <- c(
    "#440154",
    "#46327E",
    "#365C8D",
    "#277F8E",
    "#1FA187",
    "#5EAC59",
    "#9DB72B",
    "#D9C200"
  )

  ggplot2::theme(
    palette.color.continuous = viridis_gold,
    palette.fill.continuous = viridis_gold,
    palette.color.discrete = grDevices::colorRampPalette(viridis_gold),
    palette.fill.discrete = grDevices::colorRampPalette(viridis_gold),
    plot.title = ggtext::element_markdown(
      face = "bold",
      size = ggplot2::rel(1.2),
      hjust = 0.5,
      margin = ggplot2::margin(0, 0, 20, 0)
    ),
    panel.background = ggplot2::element_rect(color = "white", fill = "white"),
    plot.background = ggplot2::element_rect(color = NA),
    panel.border = ggplot2::element_rect(color = NA),
    axis.title = ggplot2::element_text(face = "plain", size = ggplot2::rel(1)),
    axis.title.x = ggtext::element_markdown(vjust = -0.2),
    axis.title.y = ggtext::element_markdown(angle = 90, vjust = 2),
    axis.line.x = ggplot2::element_line(color = "black"),
    axis.line.y = ggplot2::element_line(color = "black"),
    panel.grid.major = ggplot2::element_line(color = "#f0f0f0"),
    panel.grid.minor = ggplot2::element_blank(),
    legend.key = ggplot2::element_rect(color = NA),
    legend.key.size = grid::unit(0.5, "cm"),
    legend.title = ggtext::element_markdown(face = "italic"),
    plot.margin = ggplot2::margin(10, 5, 5, 5, "mm"),
    strip.background = ggplot2::element_rect(
      color = "#f0f0f0",
      fill = "#f0f0f0"
    ),
    strip.text = ggtext::element_markdown(
      face = "bold",
      padding = ggplot2::margin(t = 2)
    )
  )
}

.rich_annotate <- function(label, x, y, interactive) {
  geom <- if (interactive) ggplot2::GeomText else ggtext::GeomRichText
  if (interactive) {
    x <- x + 0.05
  }
  ggplot2::annotate(geom, label = label, x = x, y = y, hjust = 0, vjust = 1)
}

.rich_theme <- function(interactive) {
  if (interactive) {
    ggplot2::theme_bw()
  } else {
    ggplot2::theme_bw() +
      ggplot2::theme(
        plot.title = ggtext::element_markdown(),
        axis.title.x = ggtext::element_markdown(),
        axis.title.y = ggtext::element_markdown(),
        legend.title = ggtext::element_markdown(),
        strip.text = ggtext::element_markdown()
      )
  }
}

.corr_plot <- function(sigma) {
  corr <- stats::cov2cor(sigma)
  corr[!lower.tri(corr, diag = TRUE)] <- NA

  corr %>%
    tibble::as_tibble(.name_repair = "unique_quiet", rownames = "var_x") %>%
    dplyr::mutate(
      var_x = vctrs::vec_as_names(var_x, repair = "unique_quiet")
    ) %>%
    tidyr::pivot_longer(!var_x, names_to = "var_y", values_to = "r") %>%
    dplyr::mutate(dplyr::across(
      tidyselect::starts_with("var"),
      forcats::as_factor
    )) %>%
    ggplot2::ggplot(ggplot2::aes(x = var_x, y = var_y, fill = r)) +
    ggplot2::geom_tile() +
    ggplot2::geom_text(
      ggplot2::aes(
        label = dplyr::if_else(
          abs(r) > 0.1 & abs(r) < 1,
          as.character(round(r, 2)),
          ""
        )
      ),
      size = 3
    ) +
    ggplot2::scale_fill_gradient2(
      low = "#195b89",
      mid = "white",
      high = "#934944",
      na.value = "white",
      midpoint = 0,
      limits = c(-1, 1)
    ) +
    ggplot2::scale_x_discrete(expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_bw()
}
