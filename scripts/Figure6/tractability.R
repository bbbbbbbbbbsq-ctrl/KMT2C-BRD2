source("scripts/annotations.R", local=TRUE)
library(ggplot2)
library(dplyr)
library(tidyr)
if (!requireNamespace("ragg", quietly = TRUE)) stop("Missing R package(s): ", paste("ragg", collapse = ", "), call. = FALSE)

A_AXIS_X      <- 15
A_AXIS_Y      <- 14
A_STRIP       <- 16
A_PT_ON       <- 5.5
A_PT_OFF      <- 1.2

COL_ON        <- "#C26B51"
COL_OFF       <- "#E0E0E0"
FIG_A_W       <- 12
FIG_A_H       <- 7

out_dir <- "results/F6EF/"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

plot_df <- read.csv("data/F6/6E.csv",
                    stringsAsFactors=FALSE)
gene_rank <- plot_df %>% group_by(Gene) %>% summarize(Total = sum(Status)) %>% arrange(Total)
other_genes <- gene_rank$Gene[gene_rank$Gene != "BRD2"]
plot_df$Gene <- factor(plot_df$Gene, levels = c(as.character(other_genes), "BRD2"))
feature_order <- plot_df %>% distinct(Category, Clean_Feature) %>% arrange(Category, Clean_Feature)
plot_df$Clean_Feature <- factor(plot_df$Clean_Feature, levels = unique(feature_order$Clean_Feature))

p_bubble <- ggplot(plot_df, aes(x = Clean_Feature, y = Gene)) +
  geom_hline(aes(yintercept = Gene), color = "#EAEAEA", linewidth = 0.5) +
  geom_point(aes(size = factor(Status), color = factor(Status)), shape = 16) +
  scale_color_manual(values = c("1" = COL_ON, "0" = COL_OFF)) +
  scale_size_manual(values = c("1" = A_PT_ON, "0" = A_PT_OFF)) +
  facet_grid(. ~ Category, scales = "free_x", space = "free_x") +
  theme_bw(base_family = "Arial") +
  theme(
    text = element_text(family = "Arial", face = "bold"),
    axis.title = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = A_AXIS_X, face = "bold", color = "black"),
    axis.text.y = element_text(size = A_AXIS_Y, face = "bold", color = "black"),
    strip.background = element_blank(),
    strip.text = element_text(size = A_STRIP, face = "bold", color = "black", margin = margin(b = 8)),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "#CCCCCC", fill = NA, linewidth = 0.8),
    legend.position = "none",
    plot.margin = margin(10, 10, 10, 10)
  )

save_3fmt <- function(p, base, w, h) {
  ggsave(paste0(out_dir, base, ".pdf"), p, width = w, height = h, device = cairo_pdf)
  ragg::agg_tiff(paste0(out_dir, base, ".tiff"), width = w, height = h, units = "in", res = cfg$render_dpi, compression = "lzw", background = "white"); print(p); dev.off()
  ragg::agg_png(paste0(out_dir, base, ".png"), width = w, height = h, units = "in", res=cfg$render_dpi, background = "white"); print(p); dev.off()
}
save_3fmt(p_bubble, "Target_Tractability_Bubble_Matrix", FIG_A_W, FIG_A_H)
