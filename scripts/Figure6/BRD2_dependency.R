source("scripts/annotations.R", local=TRUE)
FS_STRIP      <- 14
FS_AXIS_X     <- 14
FS_AXIS_Y     <- 12
FS_AXIS_TIT   <- 14
FS_SIGNIF     <- 5.5
FS_NLABEL     <- 3.2
POINT_SIZE   <- 1.0
VIOLIN_ALPHA  <- 0.35
N_CUTOFF <- cfg$figure6_brd2_dependency_n_cutoff
N_COL         <- 6
EXCLUDE_PANELS<- c("OV")
GROUP_LABEL   <- "MUT"
COL_WT        <- "#5B8FA8"
COL_MUT       <- "#C26B51"

pkgs <- c("data.table","dplyr","stringr","ggplot2","ggpubr","tidyr")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package(s): ", paste(p, collapse = ", "), call. = FALSE)
library(data.table); library(dplyr); library(stringr); library(ggplot2); library(ggpubr); library(tidyr)
if (!requireNamespace("ragg", quietly = TRUE)) stop("Missing R package(s): ", paste("ragg", collapse = ", "), call. = FALSE)

group_colors <- setNames(c(COL_WT, COL_MUT), c("WT", GROUP_LABEL))
plot_font_family <- "Arial"

out_dir <- "results/F6D"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
input_file <- "data/F6/6D.csv"

df <- fread(input_file, data.table = FALSE, encoding = "UTF-8")
stopifnot(all(df$Group %in% c("WT","MUT","LOF")))
df_base <- df %>%
  mutate(CANCER_raw=toupper(Cancer), BRD2_Score=BRD2,
         KMT2C_Group=if_else(Group=="WT","WT","MUT")) %>%
  filter(is.finite(BRD2_Score))

df_base <- df_base %>%
  mutate(
    Lineage = case_when(
      str_detect(CANCER_raw, "COAD|READ|COLON|RECTUM|COLO|COLORECTAL") ~ "CRC",
      str_detect(CANCER_raw, "UCEC|UASC|ENDOMETR")                    ~ "UCEC",
      str_detect(CANCER_raw, "BREAST|BRCA|INFILTRATING DUCT|IDC")     ~ "BRCA",
      str_detect(CANCER_raw, "LUNG ADENOCARCINOMA|LUAD")              ~ "LUAD",
      str_detect(CANCER_raw, "SMALL CELL LUNG|SCLC")                  ~ "SCLC",
      str_detect(CANCER_raw, "LUNG SQUAMOUS|LUSC")                    ~ "LUSC",
      str_detect(CANCER_raw, "MELANOMA|SKCM|MEL")                     ~ "SKCM",
      str_detect(CANCER_raw, "OVARIAN|HGSOC|SOC")                     ~ "OV",
      str_detect(CANCER_raw, "PANCREA|PAAD")                          ~ "PAAD",
      str_detect(CANCER_raw, "GASTRIC|STAD|STOMACH")                  ~ "STAD",
      str_detect(CANCER_raw, "BLADDER|BLCA|UROTHEL")                  ~ "BLCA",
      str_detect(CANCER_raw, "HEPATOC|HCC|LIVER|IHCH|CHOLANG")        ~ "LIHC",
      str_detect(CANCER_raw, "GLIO|GBM|GB|BRAIN")                     ~ "GBM",
      str_detect(CANCER_raw, "OSTEOSARC|OS|SARCOMA")                  ~ "SARC",
      str_detect(CANCER_raw, "ESCC|ESOPHAGEAL")                       ~ "ESCA",
      str_detect(CANCER_raw, "PROSTATE|PRAD")                         ~ "PRAD",
      str_detect(CANCER_raw, "RENAL|RCC|KIDNEY|CCRCC")                ~ "KIRC",
      str_detect(CANCER_raw, "LEUK|AML|LYMPH|MYELOMA|NHL|DLBCL")      ~ "LAML",
      TRUE                                                            ~ "Other"
    )
  ) %>%
  filter(!Lineage %in% EXCLUDE_PANELS)

cat("\n>>> 源头排除后 df_base 里的 Lineage(应无 OV):\n")
print(sort(unique(df_base$Lineage)))
cat(">>> df_base 里 OV 行数(应为 0): ", sum(df_base$Lineage == "OV"), "\n")

core_panels <- c("Pan-cancer", "CRC", "UCEC")
other_n <- df_base %>%
  filter(KMT2C_Group == GROUP_LABEL,
         !Lineage %in% c("CRC","UCEC","Other", EXCLUDE_PANELS)) %>%
  group_by(Lineage) %>%
  summarise(n_MUT = n(), .groups = "drop") %>%
  filter(n_MUT >= N_CUTOFF) %>%
  arrange(desc(n_MUT))

other_panels <- other_n$Lineage
cat("\n=== 其他癌种 (n_MUT >= ", N_CUTOFF, ", 已排除 ",
    paste(EXCLUDE_PANELS, collapse=", "), ") ===\n", sep="")
print(other_n)

panel_order <- c(core_panels, other_panels)
cat("\n最终展示 panel (", length(panel_order), "个):", paste(panel_order, collapse=" | "), "\n")

message("Archived rows / distinct IDs: ",nrow(df_base)," / ",dplyr::n_distinct(df_base$ID))
df_pan <- df_base %>% mutate(Panel = "Pan-cancer")
df_lineage_specific <- df_base %>%
  filter(Lineage %in% c("CRC","UCEC", other_panels)) %>%
  mutate(Panel = Lineage)

df_viz <- bind_rows(df_pan, df_lineage_specific) %>%
  filter(Panel %in% panel_order) %>%
  mutate(
    Panel = factor(Panel, levels = panel_order),
    KMT2C_Group = factor(KMT2C_Group, levels = c("WT", GROUP_LABEL))
  )

cat("\n=== 各 Panel 样本量 ===\n")
print(df_viz %>% group_by(Panel, KMT2C_Group) %>%
        summarise(n=n(), .groups="drop") %>%
        pivot_wider(names_from=KMT2C_Group, values_from=n, values_fill=0))

stats_data <- df_viz %>%
  group_by(Panel) %>%
  group_modify(~ {
    g_wt  <- .x$BRD2_Score[.x$KMT2C_Group == "WT"]
    g_mut <- .x$BRD2_Score[.x$KMT2C_Group == GROUP_LABEL]
    y_max <- max(.x$BRD2_Score, na.rm=TRUE)
    y_min <- min(.x$BRD2_Score, na.rm=TRUE)
    y_range <- y_max - y_min
    y_pos_line <- y_max + 0.15 * y_range
    if (length(g_wt) < 3 | length(g_mut) < 3) {
      return(data.frame(p_val = NA_real_, y_pos = y_pos_line))
    }
    data.frame(p_val = wilcox.test(g_mut, g_wt)$p.value, y_pos = y_pos_line)
  }) %>% ungroup() %>%
  mutate(
    stars = case_when(
      is.na(p_val)  ~ "n/a",
      p_val < 0.001 ~ "***",
      p_val < 0.01  ~ "**",
      p_val < 0.05  ~ "*",
      p_val < 0.1   ~ "\u2020",
      TRUE          ~ "ns"
    )
  )

cat("\n=== 统计结果 ===\n")
print(stats_data)

n_label_data <- df_viz %>%
  group_by(Panel, KMT2C_Group) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(Panel) %>%
  mutate(y_pos_n = min(df_viz$BRD2_Score[df_viz$Panel == first(Panel)],
                       na.rm = TRUE) - 0.08) %>%
  ungroup() %>%
  mutate(label = paste0("n=", n))

n_panels <- length(panel_order)
n_row    <- ceiling(n_panels / N_COL)

p_final <- ggplot(df_viz, aes(x = KMT2C_Group, y = BRD2_Score,
                              fill = KMT2C_Group, color = KMT2C_Group)) +
  geom_violin(trim = FALSE, alpha = VIOLIN_ALPHA, color = NA, scale = "width", width = 0.85) +
  geom_point(size = POINT_SIZE, alpha = 0.6, stroke = 0, shape = 16) +
  stat_summary(
    fun = median, fun.min = function(x) quantile(x, 0.25),
    fun.max = function(x) quantile(x, 0.75),
    geom = "crossbar", width = 0.4, linewidth = 0.45,
    color = "black", fatten = 0, alpha = 0
  ) +
  stat_summary(
    fun = median, fun.min = median, fun.max = median,
    geom = "crossbar", width = 0.4, linewidth = 0.65,
    color = "black", fatten = 0
  ) +
  geom_segment(data = stats_data,
               aes(x = 1, xend = 2, y = y_pos, yend = y_pos),
               inherit.aes = FALSE, color = "black", linewidth = 0.4) +
  geom_text(data = stats_data,
            aes(x = 1.5, y = y_pos + (y_pos - y_pos*0.92), label = stars),
            inherit.aes = FALSE, size = FS_SIGNIF, fontface = "bold",
            family = plot_font_family, color = "black", vjust = -0.3) +
  facet_wrap(~ Panel, scales = "free_y", ncol = N_COL) +
  geom_text(data = n_label_data,
            aes(x = KMT2C_Group, y = y_pos_n, label = label),
            inherit.aes = FALSE, size = FS_NLABEL, fontface = "bold",
            family = plot_font_family, color = "grey25") +
  scale_fill_manual(values = group_colors) +
  scale_color_manual(values = group_colors) +
  scale_y_continuous(expand = expansion(mult = c(0.12, 0.22))) +
  theme_bw(base_size = 12, base_family = plot_font_family) +
  theme(
    text              = element_text(family = plot_font_family, face = "bold"),
    plot.title        = element_blank(),
    plot.subtitle     = element_blank(),
    strip.background  = element_rect(fill = "white", color = "black", linewidth = 0.6),
    strip.text        = element_text(face = "bold", size = FS_STRIP, color = "black",
                                     family = plot_font_family, margin = margin(t = 4, b = 4)),
    panel.grid        = element_blank(),
    panel.border      = element_rect(color = "black", fill = NA, linewidth = 0.6),
    axis.line         = element_line(linewidth = 0.4, color = "black"),
    axis.ticks        = element_line(linewidth = 0.35, color = "black"),
    axis.text.x       = element_text(face = "bold", size = FS_AXIS_X, color = "black",
                                     family = plot_font_family),
    axis.text.y       = element_text(face = "bold", size = FS_AXIS_Y, color = "black",
                                     family = plot_font_family),
    axis.title.y      = element_text(face = "bold", size = FS_AXIS_TIT, color = "black",
                                     family = plot_font_family, margin = margin(r = 8)),
    legend.position   = "none",
    panel.spacing     = grid::unit(0.8, "lines"),
    plot.margin       = margin(12, 12, 8, 8)
  ) +
  labs(x = NULL, y = "BRD2 Dependency Score")

prefix <- "Figure6D_BRD2_Dependency_AllLineages_v3"
pdf_path  <- file.path(out_dir, paste0(prefix, ".pdf"))
tiff_path <- file.path(out_dir, paste0(prefix, ".tiff"))
png_path  <- file.path(out_dir, paste0(prefix, ".png"))

W <- max(8, 2.5 * N_COL)
H <- max(5, 3 * n_row)

cairo_pdf(pdf_path, width = W, height = H, family = plot_font_family, bg = "white")
print(p_final); dev.off()

ragg::agg_tiff(tiff_path, width = W, height = H, units = "in",
               res = cfg$render_dpi, compression = "lzw", background = "white")
print(p_final); dev.off()

ragg::agg_png(png_path, width = W, height = H, units = "in", res=cfg$render_dpi, background = "white")
print(p_final); dev.off()

cat(sprintf("\n=== 完成 ===\n"))
cat(sprintf("画布: %.1f x %.1f inch, %d 个 panel (%d 行 x %d 列)\n", W, H, n_panels, n_row, N_COL))
cat(sprintf("PDF: %s | TIFF: %s | PNG: %s\n",
            ifelse(file.exists(pdf_path), "OK", "FAIL"),
            ifelse(file.exists(tiff_path), "OK", "FAIL"),
            ifelse(file.exists(png_path), "OK", "FAIL")))
