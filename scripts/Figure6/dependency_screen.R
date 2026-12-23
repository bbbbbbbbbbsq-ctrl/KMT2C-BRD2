source("scripts/annotations.R", local=TRUE)
library(data.table)
library(tidyverse)

dep_file <- "data/F6/dependency.csv"
out_dir  <- "results/F6C"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

mut_file_crc  <- "data/F6/CRC.csv"
mut_file_ucec <- "data/F6/UCEC.csv"

cat(">>> 读取 dependency 矩阵(大文件,稍等)...\n")
dep <- fread(dep_file, data.table = FALSE)
rownames(dep) <- dep[[1]]; dep[[1]] <- NULL
colnames(dep) <- gsub("\\s*\\(.*", "", colnames(dep))
cat(sprintf(">>> dependency 矩阵: %d 细胞系 × %d 基因\n", nrow(dep), ncol(dep)))

run_dep_diff <- function(mut_file, cancer_type) {
  cat(sprintf("\n========== %s LOF vs WT (跑数据) ==========\n", cancer_type))
  KMT2C <- read.csv(mut_file, header = TRUE, stringsAsFactors = FALSE)
  KMT2C_unique <- KMT2C %>%
    arrange(ID, desc(Group == "LOF"), desc(Group == "MUT")) %>%
    distinct(ID, .keep_all = TRUE)

  ids_LOF <- KMT2C_unique$ID[KMT2C_unique$Group == "LOF"]
  ids_WT  <- KMT2C_unique$ID[KMT2C_unique$Group == "WT"]
  cat(sprintf("LOF: %d, WT: %d\n", length(ids_LOF), length(ids_WT)))

  if (length(ids_LOF) < 3 || length(ids_WT) < 3) {
    warning(cancer_type, ": 样本不足 (LOF=", length(ids_LOF), ", WT=", length(ids_WT), "),跳过")
    return(NULL)
  }

  x_mat <- dep[intersect(ids_LOF, rownames(dep)), , drop = FALSE]
  y_mat <- dep[intersect(ids_WT,  rownames(dep)), , drop = FALSE]

  res_list <- lapply(colnames(dep), function(gene) {
    vx <- na.omit(as.numeric(x_mat[, gene]))
    vy <- na.omit(as.numeric(y_mat[, gene]))
    if (length(vx) < 3 || length(vy) < 3) return(NULL)
    data.frame(Gene = gene,
               diff = median(vx) - median(vy),
               p.raw = wilcox.test(vx, vy)$p.value)
  })
  res_df <- do.call(rbind, res_list)
  cat(sprintf(">>> %s 完成,%d 个基因\n", cancer_type, nrow(res_df)))

  saveRDS(res_df, file.path(out_dir, paste0("Figure6C_", cancer_type, "_dep_diff.rds")))
  res_df
}

saved_crc_dep  <- run_dep_diff(mut_file_crc,  "CRC")
saved_ucec_dep <- run_dep_diff(mut_file_ucec, "UCEC")

cat("\n>>> 数据已存入 saved_crc_dep / saved_ucec_dep!现在跑 Part 2 调字号,不用重跑。\n")

out_dir <- "results/F6C"

save_dep_csv <- function(res_df, cancer_type) {
  if (is.null(res_df)) { cat(cancer_type, "结果为空，跳过\n"); return(invisible()) }
  res_df <- res_df %>%
    mutate(FDR = p.adjust(p.raw, method = "BH")) %>%
    arrange(p.raw)
  f <- file.path(out_dir, paste0("Figure6C_", cancer_type, "_dep_diff.csv"))
  write.csv(res_df, f, row.names = FALSE, fileEncoding = "UTF-8")
  cat(sprintf(">>> 已保存 %s：%d 个基因 → %s\n", cancer_type, nrow(res_df), f))
}

save_dep_csv(saved_crc_dep,  "CRC")
save_dep_csv(saved_ucec_dep, "UCEC")

cat("\n--- BRD2 ---\n")
print(subset(saved_crc_dep,  Gene == "BRD2"))
print(subset(saved_ucec_dep, Gene == "BRD2"))

library(data.table)
library(tidyverse)
library(ggrepel)
if (!requireNamespace("ragg", quietly = TRUE)) stop("Missing R package(s): ", paste("ragg", collapse = ", "), call. = FALSE)

FS_TITLE    <- 16
FS_AXIS     <- 16
FS_AXIS_TIT <- 16
FS_GENE     <- 5
PT_BG       <- 1.3
PT_SIG      <- 2.2
PT_TARGET   <- 5.5
OFFSET_CUT <- cfg$figure6_dependency_screen_offset_cut
N_LABEL     <- 5
COL_LOFDEP  <- "#C26B51"
COL_WTDEP   <- "#5B8FA8"
COL_BG      <- "#D8D8D8"
COL_TARGET  <- "#D4A04C"
FIG_W       <- 8
FIG_H       <- 6
HIGHLIGHT   <- "BRD2"

plot_font_family <- "Arial"
out_dir  <- "results/F6C"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
dep_file <- "data/F6/dependency.csv"
mut_files <- list(CRC  = "data/F6/CRC.csv",
                  UCEC = "data/F6/UCEC.csv")

plot_diagonal <- function(cancer_type) {
  KMT2C <- read.csv(mut_files[[cancer_type]], header = TRUE, stringsAsFactors = FALSE)
  KMT2C_unique <- KMT2C %>%
    arrange(ID, desc(Group == "LOF")) %>% distinct(ID, .keep_all = TRUE)
  ids_LOF <- KMT2C_unique$ID[KMT2C_unique$Group == "LOF"]
  ids_WT  <- KMT2C_unique$ID[KMT2C_unique$Group == "WT"]

  x_mat <- dep[intersect(ids_LOF, rownames(dep)), , drop = FALSE]
  y_mat <- dep[intersect(ids_WT,  rownames(dep)), , drop = FALSE]

  df <- data.frame(
    Gene    = colnames(dep),
    LOF_dep = colMeans(x_mat, na.rm = TRUE),
    WT_dep  = colMeans(y_mat, na.rm = TRUE)
  ) %>%
    mutate(
      offset = LOF_dep - WT_dep,
      Group = case_when(
        offset >  OFFSET_CUT ~ "More dependent in LOF",
        offset < -OFFSET_CUT ~ "More dependent in WT",
        TRUE                 ~ "Similar"
      )
    )

  label_genes <- df %>%
    filter(Group != "Similar") %>%
    group_by(Group) %>% slice_max(order_by = abs(offset), n = N_LABEL) %>% ungroup() %>%
    bind_rows(filter(df, Gene == HIGHLIGHT)) %>% distinct(Gene, .keep_all = TRUE)

  brd2_row <- filter(df, Gene == HIGHLIGHT)
  grp_colors <- c("More dependent in LOF" = COL_LOFDEP,
                  "More dependent in WT"  = COL_WTDEP,
                  "Similar"               = COL_BG)

  p <- ggplot(df, aes(x = WT_dep, y = LOF_dep)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey55", linewidth = 0.5) +
    geom_point(data = filter(df, Group == "Similar"),
               color = COL_BG, size = PT_BG, alpha = 0.45) +
    geom_point(data = filter(df, Group != "Similar"),
               aes(color = Group), size = PT_SIG, alpha = 0.9) +
    geom_point(data = brd2_row, fill = COL_TARGET, color = "black",
               shape = 21, stroke = 1.0, size = PT_TARGET) +
    geom_text_repel(
      data = label_genes, aes(label = Gene, color = Group),
      size = FS_GENE, fontface = "bold.italic", family = plot_font_family,
      box.padding = 0.6, point.padding = 0.35,
      segment.color = "grey55", segment.size = 0.4,
      max.overlaps = 30, show.legend = FALSE
    ) +
    scale_color_manual(values = grp_colors, name = NULL) +
    labs(x = "Dependency in WT (mean)",
         y = "Dependency in LOF (mean)",
         title = cancer_type) +
    theme_classic(base_size = 14, base_family = plot_font_family) +
    theme(
      text       = element_text(family = plot_font_family, face = "bold"),
      plot.title = element_text(face = "bold", size = FS_TITLE, hjust = 0.5,
                                color = "black", family = plot_font_family, margin = margin(b = 8)),
      axis.text  = element_text(color = "black", face = "bold", size = FS_AXIS, family = plot_font_family),
      axis.title = element_text(face = "bold", size = FS_AXIS_TIT, color = "black", family = plot_font_family),
      axis.line  = element_line(linewidth = 0.6, color = "black"),
      axis.ticks = element_line(linewidth = 0.4, color = "black"),
      legend.position = "top",
      legend.text = element_text(face = "bold", size = 11, family = plot_font_family),
      plot.margin = margin(15, 20, 10, 10)
    ) +
    guides(color = guide_legend(override.aes = list(size = 4)))

  ob <- file.path(out_dir, paste0("Figure6C_", cancer_type, "_Diagonal"))
  cairo_pdf(paste0(ob, ".pdf"), width = FIG_W, height = FIG_H, family = plot_font_family, bg = "white"); print(p); dev.off()
  ragg::agg_tiff(paste0(ob, ".tiff"), width = FIG_W, height = FIG_H, units = "in", res = cfg$render_dpi, compression = "lzw", background = "white"); print(p); dev.off()
  ragg::agg_png(paste0(ob, ".png"), width = FIG_W, height = FIG_H, units = "in", res=cfg$render_dpi, background = "white"); print(p); dev.off()

  cat(sprintf("✓ %s 对角线散点 → PDF/TIFF/PNG\n", cancer_type))
  invisible(p)
}

plot_diagonal("CRC")
plot_diagonal("UCEC")
cat("\n>>> 完成。BRD2 金黄点若在对角线下方(LOF 轴更高)= LOF 特异依赖。\n")
