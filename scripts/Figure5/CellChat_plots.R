LOFlike <- readRDS("data/F5/LOF_like.rds")
WTlike <- readRDS("data/F5/WT_like.rds")

suppressPackageStartupMessages({
  library(CellChat)
})

weight_WT  <- WTlike@net$weight
weight_LOF <- LOFlike@net$weight

global_max_weight <- max(max(weight_WT), max(weight_LOF))
source_cell <- "Epithelial cells"

groupSize_WT  <- as.numeric(table(WTlike@idents))
groupSize_LOF <- as.numeric(table(LOFlike@idents))
global_max_size <- max(max(groupSize_WT), max(groupSize_LOF))

my_netVisual_circle <- CellChat::netVisual_circle

plot_env <- new.env(parent = environment(CellChat::netVisual_circle))

plot_env$text <- function(...) {
  args <- list(...)
  args$font <- 2
  do.call(graphics::text, args)
}

environment(my_netVisual_circle) <- plot_env

draw_cellchat_plots <- function() {

  par(mfrow = c(1, 2), family = "sans", mar = c(2, 2, 2, 2), xpd = TRUE)

  my_netVisual_circle(
    weight_WT,
    sources.use = source_cell,
    weight.scale = TRUE,
    edge.weight.max = global_max_weight,
    vertex.weight = groupSize_WT,
    vertex.weight.max = global_max_size,
    title.name = expression(bold("WT-like dominant")),
    edge.width.max = 12,
    vertex.size.max = 20,
    vertex.label.cex = 0.85
  )

  my_netVisual_circle(
    weight_LOF,
    sources.use = source_cell,
    weight.scale = TRUE,
    edge.weight.max = global_max_weight,
    vertex.weight = groupSize_LOF,
    vertex.weight.max = global_max_size,
    title.name = expression(bold("LOF-like dominant")),
    edge.width.max = 12,
    vertex.size.max = 20,
    vertex.label.cex = 0.85
  )
}

out_dir <- "results/F5/CD8T"
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

png(file.path(out_dir, "Fig6_CellChat_Final_Combined.png"),
    width = 12, height = 6, units = "in", res = 600, family = "sans", bg = "white")
draw_cellchat_plots()
dev.off()

cairo_pdf(file.path(out_dir, "Fig6_CellChat_Final_Combined.pdf"),
          width = 12, height = 6, family = "sans", bg = "white", fallback_resolution = 600)
draw_cellchat_plots()
dev.off()
