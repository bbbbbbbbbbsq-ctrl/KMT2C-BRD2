source("scripts/annotations.R", local=TRUE)
library(GRETTA)
library(tidyverse)

gretta_data_dir <- "data/F6/GRETTA/"
out_dir <- "results/F6A"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

disease_map <- list(
  CRC  = "Colon/Colorectal Cancer",
  UCEC = "Endometrial/Uterine Cancer"
)

run_gi_data_only <- function(cancer_type, core_num = 15) {
  disease <- disease_map[[cancer_type]]
  cat(sprintf("\n========== %s GI Screen (跑数据) ==========\n", cancer_type))

  message(">>> 提取 ", cancer_type, " 细胞系分组...")
  groups <- select_cell_lines(
    input_gene    = "KMT2C",
    input_disease = c(disease),
    data_dir      = gretta_data_dir
  )
  print(count(groups, Group))

  mutant_id <- groups %>%
    filter(Group %in% c("KMT2C_T-HetDel", "KMT2C_HetDel")) %>%
    pull(DepMap_ID)
  control_id <- groups %>%
    filter(Group == "Control") %>%
    pull(DepMap_ID)

  if (length(mutant_id) < 2 || length(control_id) < 2) {
    warning(cancer_type, ": 样本不足 (mutant=", length(mutant_id),
            ", control=", length(control_id), "),跳过")
    return(NULL)
  }

  message(">>> 运行 GI Screen (核心数: ", core_num, ")...")
  screen_results <- GI_screen(
    control_id = control_id,
    mutant_id  = mutant_id,
    core_num   = core_num,
    output_dir = out_dir,
    data_dir   = gretta_data_dir,
    test       = FALSE
  )

  default_csv <- file.path(out_dir, "GRETTA_GI_screen_results.csv")
  renamed_csv <- file.path(out_dir, paste0(cancer_type, "_GRETTA_GI_screen_results.csv"))
  if (file.exists(default_csv)) file.rename(default_csv, renamed_csv)

  saveRDS(screen_results, file.path(out_dir, paste0("Figure6A_", cancer_type, "_screen_results.rds")))

  cat(sprintf(">>> %s 完成,共 %d 个基因\n", cancer_type, nrow(screen_results)))
  screen_results
}

saved_crc  <- run_gi_data_only("CRC")
saved_ucec <- run_gi_data_only("UCEC")

if (is.null(saved_crc) || is.null(saved_ucec)) stop("Incomplete GRETTA screen")

library(tidyverse)
library(ggrepel)
if (!requireNamespace("ragg", quietly = TRUE)) stop("Missing R package(s): ", paste("ragg", collapse = ", "), call. = FALSE)
if (!requireNamespace("cowplot", quietly = TRUE)) stop("Missing R package(s): ", paste("cowplot", collapse = ", "), call. = FALSE)
library(cowplot)

FS_TITLE      <- 20
FS_AXIS       <- 20
FS_AXIS_TIT   <- 20
FS_GENE       <- 6
TITLE_Y       <- 0.98
TITLE_X       <- 0.5
TOP_MARGIN    <- 0.08
PT_NOTSIG     <- 1.3
PT_SIG        <- 2.2
PT_TARGET     <- 5.5
POS_CUTOFF <- cfg$figure6_gretta_pos_cutoff
NEG_CUTOFF <- cfg$figure6_gretta_neg_cutoff
PVAL_CUTOFF <- cfg$figure6_gretta_pval_cutoff
N_LABEL       <- 3
COL_HIGH      <- "#C26B51"
COL_LOW       <- "#5B8FA8"
COL_NOTSIG    <- "#D8D8D8"
COL_TARGET    <- "#D4A04C"
FIG_W         <- 8
FIG_H         <- 7
HIGHLIGHT     <- "BRD2"

plot_font_family <- "Arial"
out_dir <- "results/F6A"

gi_colors <- c("Sig_Pos" = COL_HIGH, "Sig_Neg" = COL_LOW,
               "Not_Sig" = COL_NOTSIG, "Target" = COL_TARGET)

plot_gi_screen <- function(screen_results, cancer_type) {
  if (is.null(screen_results)) { warning(cancer_type, ": 无数据"); return(NULL) }

  plot_df <- screen_results %>%
    arrange(desc(Interaction_score)) %>%
    mutate(
      Rank = row_number(),
      Point_Group = case_when(
        GeneNames == HIGHLIGHT                                  ~ "Target",
        Interaction_score >  POS_CUTOFF & Pval < PVAL_CUTOFF    ~ "Sig_Pos",
        Interaction_score <  NEG_CUTOFF & Pval < PVAL_CUTOFF    ~ "Sig_Neg",
        TRUE                                                    ~ "Not_Sig"
      )
    )

  label_genes <- plot_df %>%
    filter(Point_Group %in% c("Sig_Pos", "Sig_Neg")) %>%
    group_by(Point_Group) %>%
    slice_max(order_by = abs(Interaction_score), n = N_LABEL) %>%
    ungroup() %>%
    bind_rows(filter(plot_df, GeneNames == HIGHLIGHT)) %>%
    distinct(GeneNames, .keep_all = TRUE)

  p_core <- ggplot(plot_df, aes(x = Rank, y = Interaction_score)) +
    geom_point(data = filter(plot_df, Point_Group == "Not_Sig"),
               color = gi_colors["Not_Sig"], size = PT_NOTSIG, alpha = 0.5) +
    geom_point(data = filter(plot_df, Point_Group == "Sig_Pos"),
               color = gi_colors["Sig_Pos"], size = PT_SIG, alpha = 0.9) +
    geom_point(data = filter(plot_df, Point_Group == "Sig_Neg"),
               color = gi_colors["Sig_Neg"], size = PT_SIG, alpha = 0.9) +
    geom_point(data = filter(plot_df, GeneNames == HIGHLIGHT),
               fill = gi_colors["Target"], color = "black",
               shape = 21, stroke = 1.0, size = PT_TARGET) +
    geom_text_repel(
      data = label_genes,
      aes(label = GeneNames, color = Point_Group),
      size = FS_GENE, fontface = "bold.italic", family = plot_font_family,
      box.padding = 0.6, point.padding = 0.35,
      segment.color = "grey55", segment.size = 0.4,
      max.overlaps = 30, show.legend = FALSE
    ) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey55", linewidth = 0.4) +
    scale_color_manual(values = gi_colors) +
    labs(x = "Gene Rank", y = "Genetic Interaction Score") +
    theme_classic(base_size = 14, base_family = plot_font_family) +
    theme(
      text       = element_text(family = plot_font_family, face = "bold"),
      axis.text  = element_text(color = "black", face = "bold", size = FS_AXIS, family = plot_font_family),
      axis.title = element_text(face = "bold", size = FS_AXIS_TIT, color = "black", family = plot_font_family),
      axis.line  = element_line(linewidth = 0.6, color = "black"),
      axis.ticks = element_line(linewidth = 0.4, color = "black"),
      legend.position = "none",
      plot.margin = margin(5, 20, 10, 10)
    )

  p_final <- ggdraw() +
    draw_plot(p_core, x = 0, y = 0, width = 1, height = 1 - TOP_MARGIN) +
    draw_label(cancer_type, x = TITLE_X, y = TITLE_Y,
               fontfamily = plot_font_family, fontface = "bold",
               size = FS_TITLE, hjust = 0.5, vjust = 0.5)

  out_base  <- file.path(out_dir, paste0("Figure6A_", cancer_type, "_KMT2C_", HIGHLIGHT, "_GI_Screen"))
  pdf_path  <- paste0(out_base, ".pdf")
  tiff_path <- paste0(out_base, ".tiff")
  png_path  <- paste0(out_base, ".png")

  cairo_pdf(pdf_path, width = FIG_W, height = FIG_H, family = plot_font_family, bg = "white")
  print(p_final); dev.off()

  ragg::agg_tiff(tiff_path, width = FIG_W, height = FIG_H, units = "in",
                 res = cfg$render_dpi, compression = "lzw", background = "white")
  print(p_final); dev.off()

  ragg::agg_png(png_path, width = FIG_W, height = FIG_H, units = "in", res=cfg$render_dpi, background = "white")
  print(p_final); dev.off()

  cat(sprintf("✓ %s → PDF/TIFF/PNG 已存\n", cancer_type))
  invisible(p_final)
}

plot_gi_screen(saved_crc,  "CRC")
plot_gi_screen(saved_ucec, "UCEC")

cat("\n>>> 标题位置由 TITLE_Y 控制(0-1坐标)。调 TITLE_Y 对齐 C 图。\n")
