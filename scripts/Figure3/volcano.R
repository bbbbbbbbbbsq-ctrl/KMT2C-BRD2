source("scripts/annotations.R", local=TRUE)
if (!requireNamespace("ggrastr", quietly = TRUE)) stop("Missing R package(s): ", paste("ggrastr", collapse = ", "), call. = FALSE)
library(ggplot2); library(dplyr); library(ggrepel)
library(tidyr); library(grid); library(ggrastr)

FS_STRIP     <- 14
FS_AXIS      <- 13
FS_AXIS_TIT  <- 15
FS_GENE      <- 5
PT_BG        <- 0.6
PT_SIG       <- 2.5
TOP_N <- cfg$figure3_volcano_top_n
PANEL_W      <- 13
PANEL_H      <- 6

plot_font_family <- "Arial"
cohort_colors <- c(
  "TCGA MSI"     = "#C26B51",
  "TCGA MSS"     = "#E0A87A",
  "TCGA All"     = "#8C4A38",
  "DEPMAP MSI"   = "#5B8FA8",
  "DEPMAP MSS"   = "#A8C5D4",
  "DEPMAP All"   = "#2E5F75"
)

base_data_path <- "data/F3"
out_dir <- "results/F3"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

ucec_files <- list.files(file.path(base_data_path, "UCEC"), full.names = TRUE, pattern = "[.]csv$")
crc_files  <- list.files(file.path(base_data_path, "CRC"),  full.names = TRUE, pattern = "[.]csv$")

read_and_label_standard <- function(fpath) {
  df <- tryCatch(
    read.csv(fpath, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8-BOM"),
    error = function(e) read.csv(fpath, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
  )
  cn <- colnames(df); bad <- is.na(cn) | cn == ""
  if (any(bad)) { cn[bad] <- paste0("unnamed_col_", seq_len(sum(bad))); colnames(df) <- cn }
  all_na_cols <- sapply(df, function(x) all(is.na(x)))
  if (any(all_na_cols)) df <- df[, !all_na_cols, drop = FALSE]

  parts <- strsplit(tools::file_path_sans_ext(basename(fpath)),"_")[[1]]
  stopifnot(length(parts)==2,parts[1] %in% c("TCGA","DEPMAP"),parts[2] %in% c("MSI","MSS","All"))
  SOURCE <- parts[1]
  clean_status <- parts[2]
  TYPE_final <- paste(SOURCE, clean_status)
  df %>% mutate(
    TYPE    = TYPE_final,
    Gene    = trimws(as.character(Gene)),
    logFC   = as.numeric(logFC),
    P.Value = as.numeric(P.Value)
  )
}

generate_volcano_optimized_pdf <- function(file_list, cancer_name) {

  dt <- bind_rows(lapply(file_list, read_and_label_standard)) %>%
    filter(!is.na(Gene) & !is.na(logFC) & !is.na(P.Value))
  stopifnot(length(file_list) == length(cohort_colors), setequal(unique(dt$TYPE), names(cohort_colors)))
  dt$TYPE <- factor(dt$TYPE, levels = names(cohort_colors))

  get_top_genes <- function(data, type_name, n = TOP_N) {
    df <- data %>% filter(TYPE == type_name, P.Value < cfg$figure3_volcano_p_cut, abs(logFC) > cfg$figure3_volcano_lfc_cut) %>% distinct(Gene, .keep_all = TRUE)
    if (nrow(df) == 0) return(df[FALSE, ])
    bind_rows(df %>% filter(logFC > 0) %>% arrange(desc(logFC)) %>% slice_head(n = n),
              df %>% filter(logFC < 0) %>% arrange(logFC) %>% slice_head(n = n))
  }
  sig <- do.call(rbind, lapply(levels(dt$TYPE), function(t) get_top_genes(dt, t)))

  present_types <- levels(dt$TYPE)
  missing_types <- setdiff(present_types, names(cohort_colors))
  col_map <- if (length(missing_types) > 0) {
    c(cohort_colors, setNames(rep("#888888", length(missing_types)), missing_types))
  } else cohort_colors

  p <- ggplot(dt, aes(x = logFC, y = -log10(P.Value))) +
    geom_point_rast(color = "grey85", size = PT_BG, alpha = 0.4, raster.dpi=cfg$render_dpi) +
    coord_flip() +
    facet_grid(. ~ TYPE, scales = "free_x") +
    geom_vline(xintercept = 0, color = "grey30", linewidth = 0.4) +
    geom_hline(yintercept = -log10(cfg$figure3_volcano_p_cut), linetype = "dashed", color = "grey50", linewidth = 0.4) +
    scale_color_manual(values = col_map) +
    theme_bw(base_size = 14, base_family = plot_font_family) +
    theme(
      text             = element_text(family = plot_font_family, face = "bold"),
      legend.position  = "none",
      panel.grid       = element_blank(),
      panel.border     = element_rect(color = "black", linewidth = 0.5),
      strip.background = element_rect(fill = "white", color = "black", linewidth = 0.5),
      strip.text       = element_text(size = FS_STRIP, face = "bold", color = "black",
                                      family = plot_font_family, margin = margin(t = 4, b = 4)),
      axis.text        = element_text(size = FS_AXIS, color = "black", face = "bold",
                                      family = plot_font_family),
      axis.title       = element_text(size = FS_AXIS_TIT, face = "bold", color = "black",
                                      family = plot_font_family),
      axis.ticks       = element_line(linewidth = 0.4, color = "black"),
      panel.spacing.x  = unit(0.8, "lines")
    ) +
    labs(x = expression(bold(log[2] * "(Fold Change)")),
         y = expression(bold(-log[10] * "(" * italic(P) * "-value)")))

  if (nrow(sig) > 0) {
    p <- p +
      geom_point(data = sig, aes(color = TYPE), size = PT_SIG, alpha = 0.9) +
      geom_text_repel(
        data = sig, aes(label = Gene, color = TYPE),
        size = FS_GENE,
        fontface = "bold.italic", family = plot_font_family,
        max.overlaps = 20, box.padding = 0.3, segment.size = 0.25, min.segment.length = 0
      )
  }

  out_name <- file.path(out_dir, paste0(if (cancer_name == "UCEC") "3A_" else "3B_", cancer_name))

  cairo_pdf(file = paste0(out_name, ".pdf"), width = PANEL_W, height = PANEL_H,
            family = plot_font_family, bg = "white")
  print(p)
  dev.off()

  tiff(filename = paste0(out_name, ".tiff"), width = PANEL_W, height = PANEL_H,
       units = "in", res = cfg$render_dpi, compression = "lzw", bg = "white")
  print(p)
  dev.off()

  ggsave(paste0(out_name, ".png"), p, width = PANEL_W, height = PANEL_H, dpi=cfg$render_dpi, bg = "white")

  cat(sprintf(">>> %s 已保存 PDF+TIFF+PNG(top%d 基因)\n", cancer_name, TOP_N))
}

generate_volcano_optimized_pdf(ucec_files, "UCEC")
generate_volcano_optimized_pdf(crc_files, "CRC")
