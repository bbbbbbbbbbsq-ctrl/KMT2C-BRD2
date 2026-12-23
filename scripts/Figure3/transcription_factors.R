source("scripts/annotations.R", local=TRUE)
if (!requireNamespace("ragg", quietly = TRUE)) stop("Missing R package(s): ", paste("ragg", collapse = ", "), call. = FALSE)
library(ragg)

gc()

N_TOP <- cfg$figure3_transcription_factors_n_top
SZ_TITLE      <- 18
SZ_TF_NAME    <- 14
SZ_AXIS_X     <- 15
SZ_AXIS_TIT   <- 16
SZ_LEGEND_TIT <- 13
SZ_LEGEND_TXT <- 13
BAR_WIDTH     <- 0.75
BAR_LWD       <- 0.3
FIG_W         <- 7
FIG_H         <- 9

group_colors <- c("WT" = "#5B8FA8", "LOF" = "#C26B51")
plot_font_family <- "Arial"

library(decoupleR); library(dplyr); library(tibble); library(ggplot2); library(purrr)

data_dir <- "data/F3/diff"
out_dir  <- "results/F3"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

resolve_diff_file <- function(group_name) {
  parts <- strsplit(group_name,"_")[[1]]
  file.path(data_dir,paste0(parts[2],"_",parts[1],".csv"))
}

file_list <- list(
  "MSS_CRC"  = resolve_diff_file("MSS_CRC"),
  "MSS_UCEC" = resolve_diff_file("MSS_UCEC"),
  "MSI_CRC"  = resolve_diff_file("MSI_CRC"),
  "MSI_UCEC" = resolve_diff_file("MSI_UCEC")
)
file_list <- file_list[!is.na(file_list)]
cat("\n>>> 已找到以下数据文件:\n")
for (nm in names(file_list)) cat(sprintf("    %s: %s\n", nm, file_list[[nm]]))

net <- read.csv("data/collectri.csv", stringsAsFactors=FALSE)
stopifnot(nrow(net)>0, all(c("source","target","mor") %in% names(net)))

process_and_plot_tf_balanced <- function(file_path, group_name) {
  message(paste(">>> 正在处理:", group_name))

  ext <- tools::file_ext(file_path)
  res <- if (tolower(ext) == "csv") {
    read.csv(file_path, header = TRUE, check.names = FALSE)
  } else {
    read.delim(file_path, header = TRUE, check.names = FALSE)
  }
  colnames(res) <- make.names(colnames(res), unique = TRUE)

  gene_col <- grep("gene|symbol", colnames(res), ignore.case = TRUE, value = TRUE)[1]
  t_col    <- grep("^t$|^t\\.value$|^t_value$|^t_stat", colnames(res),
                   ignore.case = TRUE, value = TRUE)[1]
  if (is.na(gene_col) || is.na(t_col)) {
    warning(group_name, ": 找不到 gene 或 t 统计量列。"); return(NULL)
  }
  cat(sprintf("    使用列: gene = %s, t = %s\n", gene_col, t_col))

  df_for_tf <- res %>%
    filter(!is.na(!!sym(t_col)) & !!sym(gene_col) != "" & !is.na(!!sym(gene_col))) %>%
    select(all_of(c(gene_col, t_col))) %>%
    distinct(!!sym(gene_col), .keep_all = TRUE) %>%
    column_to_rownames(gene_col)

  design_vector <- df_for_tf[[t_col]]
  names(design_vector) <- rownames(df_for_tf)

  tf_activities <- run_ulm(
    mat = as.matrix(design_vector), network = net,
    .source = "source", .target = "target", .mor = "mor", minsize = 5
  )

  top_up <- tf_activities %>%
    filter(statistic == "ulm", score > 0) %>%
    slice_max(order_by = score, n = N_TOP)
  top_down <- tf_activities %>%
    filter(statistic == "ulm", score < 0) %>%
    slice_min(order_by = score, n = N_TOP)
  top_tfs <- bind_rows(top_up, top_down)

  standard_cols <- c("TRUE"  = unname(group_colors["LOF"]),
                     "FALSE" = unname(group_colors["WT"]))

  parts <- strsplit(group_name, "_")[[1]]
  plot_title <- paste(parts[2], parts[1])

  p <- ggplot(top_tfs, aes(x = reorder(source, score), y = score, fill = score > 0)) +
    geom_col(width = BAR_WIDTH, color = "black", linewidth = BAR_LWD) +
    scale_fill_manual(
      values = standard_cols,
      labels = c("TRUE" = "Increased Activity", "FALSE" = "Decreased Activity"),
      name = "Activity Direction"
    ) +
    coord_flip() +
    labs(title = plot_title,
         x = "Transcription Factors", y = "ULM Activity Score (t-value)") +
    theme_light(base_size = 13, base_family = plot_font_family) +
    theme(
      text             = element_text(family = plot_font_family, face = "bold"),
      plot.title       = element_text(face = "bold", size = SZ_TITLE, hjust = 0.5,
                                      color = "black", family = plot_font_family,
                                      margin = margin(b = 8)),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.grid.major.x = element_line(color = "#EEEEEE", linetype = "dashed"),
      panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.8),
      axis.text.x      = element_text(face = "bold", size = SZ_AXIS_X, color = "black",
                                      family = plot_font_family),
      axis.text.y      = element_text(face = "bold.italic", size = SZ_TF_NAME, color = "black",
                                      family = plot_font_family),
      axis.title       = element_text(face = "bold", size = SZ_AXIS_TIT, color = "black",
                                      family = plot_font_family),
      axis.ticks       = element_line(linewidth = 0.4, color = "black"),
      legend.position  = "top",
      legend.title     = element_text(face = "bold", size = SZ_LEGEND_TIT,
                                      family = plot_font_family),
      legend.text      = element_text(face = "bold", size = SZ_LEGEND_TXT,
                                      family = plot_font_family)
    )

  file_base <- file.path(out_dir, paste0("Figure3B_TF_Activity_Balanced_", group_name))
  pdf_path  <- paste0(file_base, ".pdf")
  tiff_path <- paste0(file_base, ".tiff")
  png_path  <- paste0(file_base, ".png")

  cairo_pdf(pdf_path, width = FIG_W, height = FIG_H, family = plot_font_family, bg = "white")
  print(p); dev.off()

  agg_tiff(filename = tiff_path, width = FIG_W, height = FIG_H,
           units = "in", res = cfg$render_dpi, compression = "lzw", background = "white")
  print(p); dev.off()

  agg_png(filename = png_path, width = FIG_W, height = FIG_H,
          units = "in", res=cfg$render_dpi, background = "white")
  print(p); dev.off()

  cat(sprintf("✓ %s → PDF:%s | TIFF:%s | PNG:%s\n", group_name,
              ifelse(file.exists(pdf_path), "OK", "FAIL"),
              ifelse(file.exists(tiff_path), "OK", "FAIL"),
              ifelse(file.exists(png_path), "OK", "FAIL")))
  return(tf_activities)
}

all_results <- imap(file_list, ~ process_and_plot_tf_balanced(.x, .y))
