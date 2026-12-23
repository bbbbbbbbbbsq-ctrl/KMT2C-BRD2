source("scripts/annotations.R", local=TRUE)
library(tidyverse)

mutation_colors <- c("WT" = "#A8B5C4", "MUT" = "#D4A04C")
sample_colors   <- c("Normal" = "#7CA982", "Tumor" = "#9B3D3D")
plot_font_family <- "Arial"

mut_dir  <- "data/F1/mut"
exp_dir  <- "data/F1/exp"
out_dir  <- "results/F1"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
target_id   <- "ENSG00000055609"
target_gene <- "KMT2C"

exp_files <- list.files(exp_dir,pattern="[.]tsv$",full.names=TRUE)
with_status <- length(exp_files) > 0 && length(list.files(mut_dir, pattern="[.]tsv$")) > 0
if (with_status) {
  cat(">>> 读取突变数据...\n")
  mut_files <- list.files(mut_dir,pattern="[.]tsv$",full.names=TRUE)
  read_mut <- function(f) {
    readr::read_tsv(f, show_col_types = FALSE) %>%
      mutate(cancer=tools::file_path_sans_ext(basename(f)))
  }
  all_mut_data <- mut_files %>% set_names() %>% map_dfr(read_mut)
  kmt2c_mut_patients <- all_mut_data %>%
    filter(Gene == target_gene) %>%
    mutate(patient_id = stringr::str_extract(as.character(ID), "^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}")) %>%
    pull(patient_id) %>% unique() %>% na.omit()

  cat(">>> 读取表达数据 (MUT vs WT)...\n")

  all_exp_data <- exp_files %>%
    map_df(~{
      cancer_code <- tools::file_path_sans_ext(basename(.x))
      read_tsv(.x, col_types = cols()) %>%
        dplyr::rename(Ensembl = 1) %>%
        mutate(Ensembl = str_remove(Ensembl, "\\..*$")) %>%
        filter(Ensembl == target_id) %>%
        pivot_longer(-Ensembl, names_to = "Sample_Barcode", values_to = "FPKM") %>%
        mutate(
          Cancer = cancer_code,
          Sample_Type = substr(Sample_Barcode, 14, 16),
          patient_id = stringr::str_extract(Sample_Barcode, "^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}")
        ) %>%
        filter(Sample_Type == "01A") %>%
        mutate(Status = if_else(patient_id %in% kmt2c_mut_patients, "MUT", "WT")) %>%
        select(Cancer, patient_id, Sample_Barcode, Status, FPKM)
    })

  valid_mw <- all_exp_data %>%
    count(Cancer, Status) %>%
    pivot_wider(names_from = Status, values_from = n, values_fill = 0) %>%
    filter(MUT >= 3 & WT >= 3) %>% pull(Cancer)

  mw_data <- all_exp_data %>% filter(Cancer %in% valid_mw)
  mw_stat <- mw_data %>%
    group_by(Cancer) %>%
    summarise(
      p.value = wilcox.test(FPKM ~ Status)$p.value,
      median_mut = median(FPKM[Status == "MUT"], na.rm = TRUE),
      y = max(FPKM, na.rm = TRUE) * 1.05, .groups = "drop"
    ) %>%
    mutate(signif = case_when(
      p.value <= 0.0001 ~ "****", p.value <= 0.001 ~ "***",
      p.value <= 0.01 ~ "**", p.value <= 0.05 ~ "*", TRUE ~ "ns"))
  mw_data$Status <- factor(mw_data$Status, levels = c("WT", "MUT"))
  mw_data$Cancer <- factor(mw_data$Cancer, levels = mw_stat$Cancer[order(-mw_stat$median_mut)])
  saved_mw <- list(data = mw_data, stat = mw_stat)
}

if (file.exists("data/F1/1D.csv")) {
  all_tn <- read.csv("data/F1/1D.csv")
  stopifnot(all(c("Sample","Cancer","Type","FPKM","Gene") %in% names(all_tn)),
            all(all_tn$Gene == target_gene), !anyDuplicated(all_tn$Sample),
            all(all_tn$Type %in% c("Tumor","Normal")), all(is.finite(all_tn$FPKM)))
} else {
  cat(">>> 读取表达数据 (Tumor vs Normal)...\n")
  all_tn <- exp_files %>%
    map_df(~{
      cancer <- tools::file_path_sans_ext(basename(.x))
      read_tsv(.x, col_types = cols()) %>%
        dplyr::rename(Ensembl = 1) %>%
        mutate(Ensembl = str_remove(Ensembl, "\\..*$")) %>%
        filter(Ensembl == target_id) %>%
        pivot_longer(-Ensembl, names_to = "Sample", values_to = "FPKM") %>%
        mutate(
          Cancer = cancer,
          Type = case_when(
            substr(Sample, 14, 16) == "01A" ~ "Tumor",
            substr(Sample, 14, 16) == "11A" ~ "Normal",
            TRUE ~ NA_character_)
        ) %>%
        select(Cancer, Sample, Type, FPKM)
    })
}

valid_tn <- all_tn %>% drop_na(Type) %>%
  count(Cancer, Type) %>%
  pivot_wider(names_from = Type, values_from = n, values_fill = 0) %>%
  filter(Normal >= 3 & Tumor >= 3) %>% pull(Cancer)

tn_data <- all_tn %>% filter(Cancer %in% valid_tn, !is.na(Type))
tn_stat <- tn_data %>%
  group_by(Cancer) %>%
  summarise(
    p.value = wilcox.test(FPKM ~ Type)$p.value,
    y = max(FPKM, na.rm = TRUE) * 1.05, .groups = "drop"
  ) %>%
  mutate(signif = case_when(
    p.value <= 0.0001 ~ "****", p.value <= 0.001 ~ "***",
    p.value <= 0.01 ~ "**", p.value <= 0.05 ~ "*", TRUE ~ "ns"))
tn_data$Type <- factor(tn_data$Type, levels = c("Normal", "Tumor"))

saved_tn <- list(data = tn_data, stat = tn_stat)
cat(">>> 数据处理完成!现在可以反复跑【第二部分】调字号,不用重读数据。\n")

FS_BASE        <- 20
FS_AXIS_X      <- 20
FS_AXIS_Y      <- 20
FS_AXIS_TITLE  <- 20
FS_SIGNIF      <- 8
FS_LEGEND_TIT  <- 18
FS_LEGEND_TXT  <- 18

PT_SIZE        <- 0.7
BOX_LWD        <- 0.6

make_plot <- function(d, s, colors, legend_name) {
  ggplot(d, aes(x = Cancer, y = FPKM, fill = .data[[names(d)[which(names(d) %in% c("Status","Type"))]]])) +
    geom_boxplot(outlier.shape = NA, alpha = 0.85, width = 0.6,
                 position = position_dodge(0.75), color = "black", linewidth = BOX_LWD) +
    geom_point(aes(color = .data[[names(d)[which(names(d) %in% c("Status","Type"))]]]),
                position = position_dodge(width = 0.75),
                size = PT_SIZE, alpha = 0.55) +
    geom_text(data = s, aes(x = Cancer, y = y, label = signif),
              inherit.aes = FALSE, size = FS_SIGNIF, fontface = "bold",
              family = plot_font_family, color = "black") +
    scale_fill_manual(values = colors, name = legend_name) +
    scale_color_manual(values = colors, guide = "none") +
    theme_classic(base_size = FS_BASE, base_family = plot_font_family) +
    labs(x = NULL, y = "KMT2C Expression (FPKM)") +
    theme(
      text         = element_text(family = plot_font_family, face = "bold"),
      axis.text.x  = element_text(angle = 45, hjust = 1, color = "black", face = "bold", size = FS_AXIS_X),
      axis.text.y  = element_text(color = "black", face = "bold", size = FS_AXIS_Y),
      axis.title.y = element_text(face = "bold", size = FS_AXIS_TITLE),
      axis.line    = element_line(linewidth = 0.5, color = "black"),
      axis.ticks   = element_line(linewidth = 0.4, color = "black"),
      legend.position = "top",
      legend.title = element_text(face = "bold", size = FS_LEGEND_TIT),
      legend.text  = element_text(face = "bold", size = FS_LEGEND_TXT)
    )
}

if (with_status) {
  p1 <- make_plot(saved_mw$data, saved_mw$stat, mutation_colors, "KMT2C Status")
  ggsave(file.path(out_dir, "S1D.pdf"), p1, width = 16, height = 8, device = cairo_pdf)
  ggsave(file.path(out_dir, "S1D.png"), p1, width = 16, height = 8, dpi=cfg$render_dpi)
  ggsave(file.path(out_dir, "S1D.tiff"), p1, width = 16, height = 8,
         dpi = cfg$render_dpi, device = "tiff", compression = "lzw")
}

p2 <- make_plot(saved_tn$data, saved_tn$stat, sample_colors, "Sample Type")
ggsave(file.path(out_dir, "1D.pdf"), p2, width = 16, height = 7, device = cairo_pdf)
ggsave(file.path(out_dir, "1D.png"), p2, width = 16, height = 7, dpi=cfg$render_dpi)
ggsave(file.path(out_dir, "1D.tiff"), p2, width = 16, height = 7,
       dpi = cfg$render_dpi, device = "tiff", compression = "lzw")


