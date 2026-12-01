#' Re-export [magrittr::%>%]
#'
#' @importFrom magrittr %>%
#'
#' @export
magrittr::`%>%`

#' [ggplot2::ggplot] Publication Theme
#'
#' Add a sleek publication-style theme to a [ggplot2::ggplot] object.
#'
#' Copied and modified from https://github.com/koundy/ggplot_theme_Publication.
#'
#' @param base_size (`numeric(1)`)
#'   Font size used in the plot. Defaults to 11.
#' @param base_family (`character(1)`)
#'   Font family to use in the plot. Defaults to "sans".
#'
#' @export
theme_publication <- function(
  base_size = defaults$FONTSIZE_DEFAULT,
  base_family = defaults$FONTFAMILY_DEFAULT
) {
  (ggthemes::theme_foundation(
    base_size = base_size,
    base_family = base_family
  ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold",
        size = ggplot2::rel(1.2),
        hjust = 0.5,
        margin = ggplot2::margin(0, 0, 20, 0)
      ),
      text = ggplot2::element_text(),
      panel.background = ggplot2::element_rect(color = "white", fill = "white"),
      plot.background = ggplot2::element_rect(color = NA),
      panel.border = ggplot2::element_rect(color = NA),
      axis.title = ggplot2::element_text(
        face = "plain",
        size = ggplot2::rel(1)
      ),
      axis.title.y = ggplot2::element_text(angle = 90, vjust = 2),
      axis.title.x = ggplot2::element_text(vjust = -0.2),
      axis.text = ggplot2::element_text(),
      axis.line.x = ggplot2::element_line(color = "black"),
      axis.line.y = ggplot2::element_line(color = "black"),
      axis.ticks = ggplot2::element_line(),
      panel.grid.major = ggplot2::element_line(color = "#f0f0f0"),
      panel.grid.minor = ggplot2::element_blank(),
      legend.key = ggplot2::element_rect(color = NA),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.box = "vertical",
      legend.key.size = grid::unit(0.5, "cm"),
      legend.title = ggplot2::element_text(face = "italic"),
      plot.margin = grid::unit(c(10, 5, 5, 5), "mm"),
      strip.background = ggplot2::element_rect(
        color = "#f0f0f0",
        fill = "#f0f0f0"
      ),
      strip.text = ggplot2::element_text(face = "bold")
    ))
}

.rich_annotate <- function(label, x, y, interactive) {
  geom <- if (interactive) "text" else ggtext::GeomRichText
  x <- if (interactive) x + 0.05 else x
  ggplot2::annotate(geom, label = label, x = x, y = y, hjust = 0, vjust = 1)
}

.rich_theme <- function(interactive) {
  if (interactive) {
    ggplot2::theme_bw()
  } else {
    ggplot2::theme_bw() +
      ggplot2::theme(
        axis.title.x = ggtext::element_markdown(),
        axis.title.y = ggtext::element_markdown()
      )
  }
}

.gls_mean <- function(x, sigma) {
  ones <- rep(1, length(x))
  sigma_inv <- MASS::ginv(sigma)
  denom <- as.numeric(t(ones) %*% sigma_inv %*% ones)
  w <- sigma_inv %*% ones / denom

  tibble::tibble_row(mu = as.numeric(t(w) %*% x), se = sqrt(1 / denom))
}
