source("scripts/annotations.R", local=TRUE)
if (!requireNamespace("ggrastr", quietly = TRUE)) stop("Missing R package(s): ", paste("ggrastr", collapse = ", "), call. = FALSE)
library(ggplot2); library(dplyr); library(tidyr); library(grid); library(ggrastr)

FS_STRIP    <- 14
FS_AXIS     <- 13
FS_AXIS_TIT <- 15
FS_ANNO     <- 4.3
PT_SIZE     <- 1.1
PANEL_W     <- 12
PANEL_H     <- 4.8
SIG_BOTH    <- FALSE

plot_font_family <- "Arial"
conc_colors <- c("Concordant" = "#C26B51", "Discordant" = "#9DB4C0")

base_data_path <- "data/F3"
out_dir <- "results/S3"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

ucec_files <- list.files(file.path(base_data_path, "UCEC"), full.names = TRUE, pattern = "*.csv")
crc_files  <- list.files(file.path(base_data_path, "CRC"),  full.names = TRUE, pattern = "*.csv")

read_label <- function(fpath) {
  df <- tryCatch(
    read.csv(fpath, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8-BOM"),
    error = function(e) read.csv(fpath, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
  )
  cn <- colnames(df); bad <- is.na(cn) | cn == ""
  if (any(bad)) { cn[bad] <- paste0("unnamed_", seq_len(sum(bad))); colnames(df) <- cn }
  df <- df[, !sapply(df, function(x) all(is.na(x))), drop = FALSE]

  parts <- strsplit(tools::file_path_sans_ext(basename(fpath)),"_")[[1]]
  stopifnot(length(parts)==2,parts[1] %in% c("TCGA","DEPMAP"),parts[2] %in% c("MSI","MSS","All"))
  SOURCE <- parts[1]
  Status <- parts[2]
  df %>% transmute(
    Gene    = trimws(as.character(Gene)),
    logFC   = as.numeric(logFC),
    P.Value = as.numeric(P.Value),
    SOURCE  = SOURCE,
    Status  = Status
  )
}

generate_consistency <- function(file_list, cancer_name) {

  dt <- bind_rows(lapply(file_list, read_label)) %>%
    filter(!is.na(Gene), Gene != "", !is.na(logFC), !is.na(P.Value))

  dt <- dt %>% group_by(SOURCE, Status, Gene) %>%
    slice_min(P.Value, n = 1, with_ties = FALSE) %>% ungroup()

  tcga <- dt %>% filter(SOURCE == "TCGA")   %>% select(Gene, Status, logFC_TCGA = logFC, P_TCGA = P.Value)
  dep  <- dt %>% filter(SOURCE == "DEPMAP") %>% select(Gene, Status, logFC_DEP  = logFC, P_DEP  = P.Value)

  merged <- inner_join(tcga, dep, by = c("Gene", "Status"))
  if (SIG_BOTH) merged <- merged %>% filter(P_TCGA < 0.05, P_DEP < 0.05)

  merged$Status <- factor(merged$Status, levels = intersect(c("MSI","MSS","All"), unique(merged$Status)))
  merged$Agree  <- ifelse(sign(merged$logFC_TCGA) == sign(merged$logFC_DEP), "Concordant", "Discordant")

  stats <- merged %>% group_by(Status) %>%
    summarise(
      n    = dplyr::n(),
      r    = if (dplyr::n() >= 3) suppressWarnings(cor(logFC_DEP, logFC_TCGA, method = "spearman")) else NA_real_,
      p    = if (dplyr::n() >= 3) suppressWarnings(cor.test(logFC_DEP, logFC_TCGA, method = "spearman")$p.value) else NA_real_,
      conc = mean(sign(logFC_TCGA) == sign(logFC_DEP)) * 100,
      .groups = "drop"
    ) %>%
    mutate(lab = sprintf("Spearman r = %.2f\n%s\nn = %d genes (%.0f%% concordant)",
                         r,
                         ifelse(is.na(p), "P = NA",
                                paste0("P ",ifelse(p < .Machine$double.eps, "", "= "),format.pval(p, digits = 2))),
                         n, conc))

  p <- ggplot(merged, aes(logFC_DEP, logFC_TCGA)) +
    geom_hline(yintercept = 0, color = "grey80", linewidth = 0.3) +
    geom_vline(xintercept = 0, color = "grey80", linewidth = 0.3) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.4) +
    geom_point_rast(aes(color = Agree), size = PT_SIZE, alpha = 0.6, raster.dpi=cfg$render_dpi) +
    geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 0.5, fill = "grey80") +
    geom_text(data = stats, aes(x = -Inf, y = Inf, label = lab),
              hjust = -0.05, vjust = 1.15, size = FS_ANNO, fontface = "bold",
              family = plot_font_family, lineheight = 0.95, inherit.aes = FALSE) +
    facet_wrap(~ Status, nrow = 1, scales = "free") +
    scale_color_manual(values = conc_colors, name = NULL) +
    theme_bw(base_size = 14, base_family = plot_font_family) +
    theme(
      text             = element_text(family = plot_font_family, face = "bold"),
      legend.position  = "bottom",
      panel.grid       = element_blank(),
      panel.border     = element_rect(color = "black", linewidth = 0.5),
      strip.background = element_rect(fill = "white", color = "black", linewidth = 0.5),
      strip.text       = element_text(size = FS_STRIP, face = "bold", color = "black",
                                      family = plot_font_family, margin = margin(t = 4, b = 4)),
      axis.text        = element_text(size = FS_AXIS, color = "black", face = "bold", family = plot_font_family),
      axis.title       = element_text(size = FS_AXIS_TIT, face = "bold", color = "black", family = plot_font_family),
      axis.ticks       = element_line(linewidth = 0.4, color = "black"),
      panel.spacing.x  = unit(0.8, "lines")
    ) +
    labs(x = expression(bold("DepMap " * log[2] * "(Fold Change)")),
         y = expression(bold("TCGA " * log[2] * "(Fold Change)")))

  out_name <- file.path(out_dir, paste0("FigS_Concordance_", cancer_name))
  cairo_pdf(paste0(out_name, ".pdf"), width = PANEL_W, height = PANEL_H, family = plot_font_family, bg = "white")
  print(p); dev.off()
  tiff(paste0(out_name, ".tiff"), width = PANEL_W, height = PANEL_H, units = "in", res = cfg$render_dpi, compression = "lzw", bg = "white")
  print(p); dev.off()
  ggsave(paste0(out_name, ".png"), p, width = PANEL_W, height = PANEL_H, dpi=cfg$render_dpi, bg = "white")

  cat(sprintf(">>> %s 一致性图已保存(PDF+TIFF+PNG)。各层统计：\n", cancer_name))
  print(as.data.frame(stats[, c("Status","n","r","p","conc")]))
}

generate_consistency(ucec_files, "UCEC")
generate_consistency(crc_files,  "CRC")
