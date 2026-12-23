source("scripts/annotations.R", local=TRUE)
library(dplyr); library(ggplot2); library(patchwork)
if (!requireNamespace("ragg", quietly = TRUE)) stop("Missing R package(s): ", paste("ragg", collapse = ", "), call. = FALSE)

files <- list(
  CRC  = list(gretta = "data/F6/CRC_GRETTA.csv.gz",
              depmap = "data/F6/CRC_dependency.csv.gz"),
  UCEC = list(gretta = "data/F6/UCEC_GRETTA.csv.gz",
              depmap = "data/F6/UCEC_dependency.csv.gz")
)

out_dir <- "results/S6"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

FONT <- "Arial"; HIGHLIGHT <- "BRD2"
COL_DIST   <- "#B9C4CC"
COL_FILLG  <- "#C26B51"
COL_FILLD  <- "#5B8FA8"
COL_TARGET <- "#D4A04C"

make_panels <- function(cancer) {
  gr <- read.csv(files[[cancer]]$gretta, stringsAsFactors = FALSE)
  dp <- read.csv(files[[cancer]]$depmap, stringsAsFactors = FALSE)

  gi   <- gr$Interaction_score; names(gi) <- gr$GeneNames
  ddep <- dp$diff;              names(ddep) <- dp$Gene
  gi <- gi[is.finite(gi)]; ddep <- ddep[is.finite(ddep)]

  brd2_gi <- gi[HIGHLIGHT]; brd2_dd <- ddep[HIGHLIGHT]
  pr_gi <- mean(gi   < brd2_gi) * 100
  pr_dd <- mean(ddep < brd2_dd) * 100

  dens_plot <- function(vals, brd2_val, pct, fillcol, xlab, ttl) {
    d <- data.frame(v = vals)
    ggplot(d, aes(v)) +
      geom_density(fill = fillcol, color = NA, alpha = 0.55, adjust = 1) +
      geom_vline(xintercept = brd2_val, color = COL_TARGET, linewidth = 1.1) +
      annotate("point", x = brd2_val, y = 0, fill = COL_TARGET, color = "black",
               shape = 21, stroke = 1.0, size = 4.5) +
      annotate("text", x = brd2_val, y = Inf,
               label = sprintf("BRD2\n%.2f\n(top %.1f%%)", brd2_val, 100 - pct),
               hjust = ifelse(pct > 60, 1.1, -0.1), vjust = 1.3,
               size = 4.2, fontface = "bold", family = FONT, lineheight = 0.95, color = "black") +
      labs(x = xlab, y = "Density", title = ttl) +
      theme_classic(base_size = 13, base_family = FONT) +
      theme(text = element_text(family = FONT, face = "bold"),
            plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
            axis.text  = element_text(color = "black", face = "bold"),
            axis.title = element_text(face = "bold", color = "black"),
            axis.line  = element_line(linewidth = 0.6, color = "black"),
            axis.ticks = element_line(linewidth = 0.4, color = "black"))
  }

  p_gi <- dens_plot(gi,   brd2_gi, pr_gi, COL_FILLG,
                    "GRETTA Genetic Interaction Score", paste0(cancer, " — GRETTA GI score"))
  p_dd <- dens_plot(ddep, brd2_dd, pr_dd, COL_FILLD,
                    "DepMap \u0394Dependency (median LOF \u2212 WT)", paste0(cancer, " — DepMap dependency diff"))

  cat(sprintf("%s BRD2: GI=%.3f (top %.1f%%)  |  dDep=%.3f (top %.1f%%)\n",
              cancer, brd2_gi, 100 - pr_gi, brd2_dd, 100 - pr_dd))
  list(gi = p_gi, dd = p_dd)
}

save_one <- function(cancer) {
  pp <- make_panels(cancer)
  fig <- (pp$gi / pp$dd) + plot_annotation(
    title = cancer,
    theme = theme(plot.title = element_text(face = "bold", size = 14, hjust = 0.5, family = FONT)))
  ob <- file.path(out_dir, paste0("FigS6b_BRD2_rank_", cancer))
  ragg::agg_png(paste0(ob, ".png"),  width = 6.5, height = 7.5, units = "in", res=cfg$render_dpi, background = "white"); print(fig); dev.off()
  ragg::agg_tiff(paste0(ob, ".tiff"), width = 6.5, height = 7.5, units = "in", res = cfg$render_dpi, compression = "lzw", background = "white"); print(fig); dev.off()
  cairo_pdf(paste0(ob, ".pdf"), width = 6.5, height = 7.5, family = FONT, bg = "white"); print(fig); dev.off()
  cat(sprintf(">>> 已输出 %s\n", ob))
}

save_one("CRC")
save_one("UCEC")
