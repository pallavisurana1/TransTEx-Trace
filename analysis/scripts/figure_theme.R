# Shared figure settings for every TransTEx plotting script.
# Source with:
#   source(file.path(dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]))),"figure_theme.R"))
# Edit the four constants below to rescale text in all figures at once.
suppressPackageStartupMessages(library(ggplot2))

TX_BASE  <- 14    # axis titles, titles (pt)
TX_SMALL <- 12    # tick labels, legends, captions (pt)
TX_LAB   <- 4.2   # geom_text/geom_label size in mm (about 12 pt)
TX_DPI   <- 600   # raster resolution; the PDFs stay vector

# Bold, large, low-whitespace theme. style: "minimal", "classic" or "void".
tx_theme <- function(style = c("minimal", "classic", "void")) {
    style <- match.arg(style)
    base <- switch(style,
        minimal = theme_minimal(base_size = TX_BASE),
        classic = theme_classic(base_size = TX_BASE),
        void    = theme_void(base_size = TX_BASE))
    out <- base + theme(
        text            = element_text(face = "bold", colour = "black"),
        plot.title      = element_text(face = "bold", size = TX_BASE + 1,
                                       margin = margin(0, 0, 3, 0)),
        plot.caption    = element_text(face = "plain", size = TX_SMALL - 1, hjust = 0),
        strip.text      = element_text(face = "bold", size = TX_SMALL + 1),
        legend.text     = element_text(face = "bold", size = TX_SMALL),
        legend.title    = element_text(face = "bold", size = TX_SMALL),
        legend.margin   = margin(0, 0, 0, 0),
        legend.box.spacing = grid::unit(2, "pt"),
        legend.key.size = grid::unit(0.9, "lines"),
        panel.spacing   = grid::unit(6, "pt"),
        plot.margin     = margin(3, 6, 3, 3))
    if (style != "void") {
        out <- out + theme(
            axis.text  = element_text(face = "bold", size = TX_SMALL, colour = "black"),
            axis.title = element_text(face = "bold", size = TX_BASE))
    }
    out
}
