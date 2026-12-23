source("scripts/annotations.R", local=TRUE)
library(tidyverse)
library(patchwork)

out_dir <- "results/F1"
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
FILTER_MODE    <- "topN"
TOP_N <- cfg$figure1_fig1c_top_n
MIN_CELL_LINES <- cfg$figure1_fig1c_min_cell_lines

DROP_PAN       <- TRUE

COL_LOF  <- "#C26B51"
COL_NUM  <- "#5B8FA8"

FS_TITLE     <- 9.5
FS_CANCER    <- 9.5
FS_AXIS_X    <- 8.5
FS_AXIS_TIT  <- 9.5
FS_BARLABEL  <- 3

BAR_WIDTH    <- 0.68

df_raw <- read.csv("data/F1/1C.csv")
stopifnot(all(c("Cancer","Num","LOF") %in% names(df_raw)),all(between(df_raw$LOF,0,1)))
df_raw$LOF_pct <- df_raw$LOF * 100

if (DROP_PAN) df_raw <- df_raw %>% filter(Cancer != "Pan")

if (FILTER_MODE == "topN") {
  df <- df_raw %>%
    arrange(desc(Num)) %>%
    slice_head(n = TOP_N) %>%
    arrange(LOF_pct) %>%
    mutate(Cancer = factor(Cancer, levels = Cancer))
} else {
  df <- df_raw %>%
    filter(Num >= MIN_CELL_LINES) %>%
    arrange(LOF_pct) %>%
    mutate(Cancer = factor(Cancer, levels = Cancer))
}

cat("============================================\n")
cat(">>> 模式:", FILTER_MODE, if (FILTER_MODE=="topN") paste("(Top", TOP_N, ")") else paste("(n >=", MIN_CELL_LINES, ")"), "\n")
cat(">>> 保留癌种数:", nrow(df), "\n")
cat(">>> 保留:", paste(as.character(df$Cancer), collapse = ", "), "\n")
excluded <- df_raw %>% filter(!Cancer %in% df$Cancer) %>% arrange(desc(Num))
if (nrow(excluded) > 0)
  cat(">>> 剔除:", paste0(excluded$Cancer, "(", excluded$Num, ")", collapse = ", "), "\n")
cat("============================================\n")

med_lof <- median(df$LOF_pct)
med_num <- median(df$Num)

base_theme <- theme_classic(base_size = 9, base_family = "sans") +
  theme(
    text = element_text(face = "bold", color = "black"),
    axis.text.x = element_text(size = FS_AXIS_X, face = "bold", color = "black"),
    axis.title.x = element_text(size = FS_AXIS_TIT, face = "bold"),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.title = element_text(size = FS_TITLE, face = "bold", hjust = 0.5, margin = margin(b = 5)),
    plot.margin = margin(3, 4, 3, 2, "mm"),
    panel.grid.major.y = element_line(color = "grey93", linewidth = 0.3)
  )

p_lof <- ggplot(df, aes(x = Cancer, y = LOF_pct)) +
  geom_col(width = BAR_WIDTH, fill = COL_LOF, color = NA) +
  geom_hline(yintercept = med_lof, linetype = "dashed", color = "grey35", linewidth = 0.45) +
  geom_text(aes(label = paste0(round(LOF_pct, 1), "%")),
            hjust = -0.15, size = FS_BARLABEL, fontface = "bold", family = "sans", color = "black") +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.22))) +
  labs(x = NULL, y = "% LOF", title = "% KMT2C LOF in cell lines") +
  base_theme +
  theme(axis.text.y = element_text(size = FS_CANCER, face = "bold", color = "black"))

p_num <- ggplot(df, aes(x = Cancer, y = Num)) +
  geom_col(width = BAR_WIDTH, fill = COL_NUM, color = NA) +
  geom_hline(yintercept = med_num, linetype = "dashed", color = "grey35", linewidth = 0.45) +
  geom_text(aes(label = Num),
            hjust = -0.25, size = FS_BARLABEL, fontface = "bold", family = "sans", color = "black") +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "Num. cell lines", title = "Num. DepMap lines") +
  base_theme +
  theme(axis.text.y = element_blank())

p_combined <- p_lof + p_num + plot_layout(widths = c(1, 1))

n_keep <- nrow(df)
W <- 130 / 25.4
H <- max(70, n_keep * 7 + 30) / 25.4

ggsave(file.path(out_dir, "1C.pdf"),
       p_combined, width = W, height = H, device = cairo_pdf, bg = "white")
ggsave(file.path(out_dir, "1C.png"),
       p_combined, width = W, height = H, dpi=cfg$render_dpi, bg = "white")
ggsave(file.path(out_dir, "1C.tiff"),
       p_combined, width = W, height = H, dpi = cfg$render_dpi, device = "tiff",
       compression = "lzw", bg = "white")
cat(">>> 完成! 保留", n_keep, "个癌种,图高", round(H*25.4), "mm\n")
