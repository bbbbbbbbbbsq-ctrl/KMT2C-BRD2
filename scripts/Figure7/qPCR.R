source("scripts/annotations.R", local=TRUE)
required_packages <- c("ggplot2", "dplyr", "ragg")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop("Missing R package(s): ", paste(missing_packages, collapse = ", "), call. = FALSE)
}

library(ggplot2)
library(dplyr)

brd2_csv <- "data/F7/BRD2.csv"
gene_csv <- "data/F7/genes.csv"
out_dir <- "results/F7"
ref_gene <- "GAPDH"
err_type <- "sd"
invalid_ct <- cfg$figure7_qpcr_invalid_ct

cell_line_order <- study_values("Figure7/qPCR.R", "cell_line_order")
downstream_gene_order <- study_values("Figure7/qPCR.R", "downstream_gene_order")

cols <- c("si-NC" = "#A8B5C4", "si-BRD2" = "#D4A04C")

fonts <- list(
  title = 17,
  axis_y = 11,
  axis_num = 10,
  axis_x = 10,
  star = 4.0
)

fig_w <- 2.25
fig_h <- 3.10

check_required_columns <- function(data, required, file_label) {
  missing <- setdiff(required, names(data))
  if (length(missing) > 0) {
    stop(
      file_label, " is missing columns: ", paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
}

read_three_well_csv <- function(path, id_columns, file_label) {
  if (!file.exists(path)) {
    stop("File not found: ", path, call. = FALSE)
  }

  data <- read.csv(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8-BOM"
  )

  ct_columns <- c("Ct1", "Ct2", "Ct3")
  required <- c(id_columns, "Group", "Gene", ct_columns)
  check_required_columns(data, required, file_label)
  keys <- data[, c(id_columns, "Group", "Gene"), drop = FALSE]
  stopifnot(!anyNA(keys), !anyDuplicated(keys), all(nzchar(trimws(as.character(keys$Rep)))))

  data <- data %>%
    mutate(
      Group = as.character(Group),
      Gene = as.character(Gene),
      across(all_of(ct_columns), as.numeric)
    )

  ct_matrix <- as.matrix(data[, ct_columns, drop = FALSE])
  invalid <- !is.finite(ct_matrix) | ct_matrix < invalid_ct
  if (any(invalid)) {
    bad_rows <- unique(which(invalid, arr.ind = TRUE)[, "row"])
    stop(
      file_label, " contains invalid Ct values in row(s): ",
      paste(bad_rows + 1, collapse = ", "),
      call. = FALSE
    )
  }

  data$Ct_mean <- rowMeans(ct_matrix)
  data$Ct_tech_SD <- apply(ct_matrix, 1, sd)

  bad_groups <- setdiff(unique(data$Group), c("si-NC", "si-BRD2"))
  if (length(bad_groups) > 0) {
    stop(
      file_label, " contains unexpected Group value(s): ",
      paste(bad_groups, collapse = ", "),
      call. = FALSE
    )
  }

  data
}

stars <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.0001) return("****")
  if (p < 0.001) return("***")
  if (p < 0.01) return("**")
  if (p < 0.05) return("*")
  "ns"
}

format_pvalue <- function(p) {
  if (is.na(p)) return("p = NA")
  if (p < 0.001) return(sprintf("p = %.2e", p))
  sprintf("p = %.3f", p)
}

get_pvalue <- function(d) {
  nc <- d[d$cond == "si-NC", c("Rep", "dCt")]
  si <- d[d$cond == "si-BRD2", c("Rep", "dCt")]
  stopifnot(nrow(nc) >= 2, !anyDuplicated(nc$Rep), !anyDuplicated(si$Rep),
            setequal(nc$Rep, si$Rep), all(is.finite(nc$dCt)), all(is.finite(si$dCt)))
  t.test(nc$dCt, si$dCt[match(nc$Rep, si$Rep)], paired = TRUE, alternative = "two.sided")$p.value
}

make_one <- function(d, g, show_exact_p = FALSE) {
  d <- d %>%
    mutate(cond = factor(cond, levels = c("si-NC", "si-BRD2")))

  s <- d %>%
    group_by(cond) %>%
    summarise(
      mean = mean(rel),
      sd = sd(rel),
      n = dplyr::n(),
      .groups = "drop"
    ) %>%
    mutate(
      sd = if_else(is.na(sd), 0, sd),
      sem = sd / sqrt(n),
      err = if (err_type == "sem") sem else sd
    )

  pval <- get_pvalue(d)
  p_label <- if (show_exact_p) format_pvalue(pval) else stars(pval)
  ymax <- max(c(d$rel, s$mean + s$err), na.rm = TRUE)

  ggplot(s, aes(cond, mean, fill = cond)) +
    geom_col(width = 0.62, color = "black", linewidth = 0.4) +
    geom_errorbar(
      aes(ymin = mean - err, ymax = mean + err),
      width = 0.2, linewidth = 0.4
    ) +
    geom_point(
      data = d,
      aes(cond, rel),
      inherit.aes = FALSE,
      shape = 21,
      size = 1.4,
      stroke = 0.3,
      color = "black",
      fill = "white"
    ) +
    annotate(
      "segment",
      x = 1, xend = 2,
      y = ymax * 1.08, yend = ymax * 1.08,
      linewidth = 0.4
    ) +
    annotate(
      "text",
      x = 1.5,
      y = ymax * 1.10,
      label = p_label,
      size = fonts$star,
      fontface = "bold",
      vjust = 0
    ) +
    scale_fill_manual(values = cols) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(x = NULL, y = "Relative mRNA expression", title = g) +
    theme_classic(base_family = "Arial") +
    theme(
      legend.position = "none",
      plot.title = element_text(
        size = fonts$title,
        face = "bold",
        hjust = 0.5
      ),
      axis.title.y = element_text(size = fonts$axis_y, face = "bold"),
      axis.text.y = element_text(size = fonts$axis_num, color = "black"),
      axis.text.x = element_text(
        size = fonts$axis_x,
        face = "bold",
        color = "black"
      ),
      axis.line = element_line(linewidth = 0.4),
      axis.ticks = element_line(linewidth = 0.4)
    )
}

save_all <- function(p, base, w, h) {
  ggsave(
    paste0(base, ".png"), p,
    width = w, height = h, dpi=cfg$render_dpi, bg = "white"
  )

  pdf_device <- if (capabilities("cairo")) cairo_pdf else "pdf"
  ggsave(
    paste0(base, ".pdf"), p,
    width = w, height = h, device = pdf_device, bg = "white"
  )

  ragg::agg_tiff(
    paste0(base, ".tiff"),
    width = w, height = h, units = "in",
    res=cfg$render_dpi, compression = "lzw", background = "white"
  )
  print(p)
  invisible(dev.off())
}

report_one <- function(d, label) {
  pv <- get_pvalue(d)
  fold <- mean(d$rel[d$cond == "si-BRD2"])
  message(
    sprintf(
      "%-20s Fold(si)=%.3f  p=%s  %s",
      label,
      fold,
      ifelse(is.na(pv), "NA", format(pv, digits = 3)),
      stars(pv)
    )
  )
}

brd2_raw <- read_three_well_csv(
  brd2_csv,
  id_columns = c("Cell", "Rep"),
  file_label = "BRD2/GAPDH CSV"
)

brd2_ref <- brd2_raw %>%
  filter(Gene == ref_gene) %>%
  select(Cell, Rep, Group, Ct_ref = Ct_mean)

brd2_dat <- brd2_raw %>%
  filter(Gene == "BRD2") %>%
  left_join(brd2_ref, by = c("Cell", "Rep", "Group"))

if (any(is.na(brd2_dat$Ct_ref))) {
  stop("Some BRD2 rows do not have a matching GAPDH row.", call. = FALSE)
}

brd2_dat <- brd2_dat %>%
  mutate(dCt = Ct_mean - Ct_ref)

brd2_baseline <- brd2_dat %>%
  filter(Group == "si-NC") %>%
  group_by(Cell) %>%
  summarise(dCt_NC = mean(dCt), .groups = "drop")

brd2_dat <- brd2_dat %>%
  left_join(brd2_baseline, by = "Cell") %>%
  mutate(
    ddCt = dCt - dCt_NC,
    rel = 2^(-ddCt),
    cond = Group
  )

gene_raw <- read_three_well_csv(
  gene_csv,
  id_columns = c("Cell", "Rep"),
  file_label = "AXL/LAMB3/ITGA3/NRP/GAPDH CSV"
)

if (any(gene_raw$Gene == "NRP3", na.rm = TRUE)) {
  warning("NRP3 is outside the specified targets. These rows are excluded and are not assigned to NRP1.")
}

gene_ref <- gene_raw %>%
  filter(Gene == ref_gene) %>%
  select(Cell, Rep, Group, Ct_ref = Ct_mean)

gene_dat <- gene_raw %>%
  filter(Gene != ref_gene, Gene %in% downstream_gene_order) %>%
  left_join(gene_ref, by = c("Cell", "Rep", "Group"))

if (any(is.na(gene_dat$Ct_ref))) {
  stop("Some target-gene rows do not have a matching GAPDH row.", call. = FALSE)
}

gene_dat <- gene_dat %>%
  mutate(dCt = Ct_mean - Ct_ref)

gene_baseline <- gene_dat %>%
  filter(Group == "si-NC") %>%
  group_by(Cell, Gene) %>%
  summarise(dCt_NC = mean(dCt), .groups = "drop")

gene_dat <- gene_dat %>%
  left_join(gene_baseline, by = c("Cell", "Gene")) %>%
  mutate(
    ddCt = dCt - dCt_NC,
    rel = 2^(-ddCt),
    cond = Group
  )

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

brd2_plots <- list()
for (cell_line in cell_line_order) {
  d <- brd2_dat %>% filter(Cell == cell_line)
  if (nrow(d) == 0) {
    message("Skip (no data): BRD2 / ", cell_line)
    next
  }

  plot_title <- cell_line
  p <- make_one(d, plot_title)
  brd2_plots[[cell_line]] <- p

  save_all(
    p,
    file.path(out_dir, paste0("qPCR_BRD2_", cell_line)),
    fig_w,
    fig_h
  )
  report_one(d, paste0("BRD2 / ", cell_line))
}
hct116_brd2 <- brd2_dat %>%
  filter(Cell == "HCT116")

if (nrow(hct116_brd2) == 0) {
  message("Skip (no data): extra BRD2-titled HCT116 plot")
} else {
  p_brd2_title <- make_one(hct116_brd2, "BRD2")

  save_all(
    p_brd2_title,
    file.path(out_dir, "qPCR_BRD2_HCT116_title_BRD2"),
    fig_w,
    fig_h
  )
}
downstream_plots <- list()
for (g in downstream_gene_order) {
  d <- gene_dat %>% filter(Cell == "HCT116", Gene == g)
  if (nrow(d) == 0) {
    message("Skip (no data): ", g)
    next
  }

  p <- make_one(d, g, show_exact_p = identical(g, "AXL"))
  downstream_plots[[g]] <- p

  save_all(
    p,
    file.path(out_dir, paste0("qPCR_", g, "_HCT116")),
    fig_w,
    fig_h
  )
  report_one(d, paste0(g, " / HCT116"))
}

message("\nFinished. Figures are in: ", out_dir)
