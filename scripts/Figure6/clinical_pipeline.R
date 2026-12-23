source("scripts/annotations.R", local=TRUE)
library(ggplot2)
library(dplyr)
if (!requireNamespace("ragg", quietly = TRUE)) stop("Missing R package(s): ", paste("ragg", collapse = ", "), call. = FALSE)

B_AXIS_X      <- 16
B_AXIS_Y      <- 13
B_POINT       <- 9
B_LABEL       <- 3.5
B_LEGEND_TIT  <- 12
B_LEGEND_TXT  <- 11
COL_ONCO      <- "#C26B51"
COL_CARDIO    <- "#5B8FA8"
COL_TRACK     <- "#E5E5E5"
TOP_MARGIN    <- 40
FIG_W         <- 9
FIG_H         <- 7

plot_font_family <- "Arial"
out_dir <- "results/F6EF/"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

drug_df <- read.csv("data/F6/6F.csv",stringsAsFactors=FALSE)
phase_levels <- c("Phase I", "Phase I/II", "Phase II", "Phase III", "Approval")
phase_num    <- setNames(seq_along(phase_levels), phase_levels)
drug_df$Phase_x <- phase_num[drug_df$Phase]

drug_df <- drug_df %>% arrange(Phase_x, Reports)
drug_df$Drug <- factor(drug_df$Drug, levels = drug_df$Drug)

p_pipeline <- ggplot(drug_df, aes(y = Drug)) +
  geom_segment(aes(x = 1, xend = Phase_x, y = Drug, yend = Drug),
               color = COL_TRACK, linewidth = 2.2, lineend = "round") +
  geom_point(aes(x = Phase_x, color = Area), size = B_POINT) +
  geom_text(aes(x = Phase_x, label = Reports), color = "white",
            fontface = "bold", size = B_LABEL, family = plot_font_family) +
  scale_color_manual(values = c("Oncology" = COL_ONCO,
                                "Cardiovascular / Metabolic" = COL_CARDIO),
                     name = "Therapeutic area") +
  scale_x_continuous(
    breaks = phase_num, labels = names(phase_num),
    limits = c(0.5, 5.5), position = "top"
  ) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_family = plot_font_family) +
  theme(
    text             = element_text(family = plot_font_family, face = "bold"),
    axis.text.x      = element_text(size = B_AXIS_X, face = "bold", color = "black",
                                    angle = 0, hjust = 0.5, margin = margin(b = 8)),
    axis.text.y      = element_text(size = B_AXIS_Y, face = "bold", color = "black"),
    panel.grid.major.x = element_line(color = "#F3F3F3", linewidth = 0.6),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position  = "bottom",
    legend.title     = element_text(size = B_LEGEND_TIT, face = "bold"),
    legend.text      = element_text(size = B_LEGEND_TXT, face = "bold"),
    plot.margin      = margin(t = TOP_MARGIN, r = 30, b = 10, l = 10)
  )

base <- "BRD2_Clinical_Pipeline_Matrix_v2"
ggsave(paste0(out_dir, base, ".pdf"), p_pipeline, width = FIG_W, height = FIG_H, device = cairo_pdf)
ragg::agg_tiff(paste0(out_dir, base, ".tiff"), width = FIG_W, height = FIG_H, units = "in",
               res = cfg$render_dpi, compression = "lzw", background = "white"); print(p_pipeline); dev.off()
ragg::agg_png(paste0(out_dir, base, ".png"), width = FIG_W, height = FIG_H, units = "in",
              res=cfg$render_dpi, background = "white"); print(p_pipeline); dev.off()

write.csv(drug_df, paste0(out_dir, "6F.csv"), row.names = FALSE)

cat("\n=== 图 B 完成(顶部不截断)===\n")
