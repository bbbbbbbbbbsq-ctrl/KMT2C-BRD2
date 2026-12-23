source("scripts/annotations.R", local=TRUE)
ROOT_DIR  <- "data/F1/methyl/"
OUT_DIR   <- "results/F1/"
if (!dir.exists(OUT_DIR))   dir.create(OUT_DIR,   recursive = TRUE)

.kmt2c_load_deps <- function() {
  packages <- c("data.table", "dplyr", "tidyr", "ggplot2", "stringr", "BiocManager")
  for (pkg in packages) if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing R package(s): ", paste(pkg, collapse = ", "), call. = FALSE)
  suppressPackageStartupMessages({
    library(data.table); library(dplyr); library(tidyr); library(ggplot2)
  })
  invisible(NULL)
}

.kmt2c_get_clean_probes <- function() {
  cat(">>> 提取 KMT2C 启动子探针并做 QC...\n")
  anno450k <- read.csv("data/F1/probes.csv", stringsAsFactors=FALSE)
  stopifnot(all(c("Name","UCSC_RefGene_Name","UCSC_RefGene_Group","Probe_rs") %in% names(anno450k)))
  probe_info <- anno450k %>% as.data.frame() %>%
    dplyr::select(Name, UCSC_RefGene_Name, UCSC_RefGene_Group) %>%
    tidyr::separate_rows(UCSC_RefGene_Name, UCSC_RefGene_Group, sep = ";")
  target_hits <- probe_info %>%
    dplyr::filter(grepl("^\\s*KMT2C\\s*$", UCSC_RefGene_Name, ignore.case = TRUE) |
                    grepl("^\\s*MLL3\\s*$",  UCSC_RefGene_Name, ignore.case = TRUE))
  promoter_hits <- target_hits %>%
    dplyr::filter(UCSC_RefGene_Group %in% c("TSS1500", "TSS200", "5'UTR", "1stExon"))
  raw_probes <- unique(promoter_hits$Name)
  cat(sprintf("    初步启动子探针: %d 个\n", length(raw_probes)))
  bad_snp_probes <- anno450k$Name[!is.na(anno450k$Probe_rs) & nzchar(anno450k$Probe_rs)]
  clean_probes <- setdiff(raw_probes, bad_snp_probes)
  cat(sprintf("    去除 SNP 后剩余: %d 个\n", length(clean_probes)))
  if (length(clean_probes) == 0) stop("QC 后没有剩余探针!")
  clean_probes
}

.kmt2c_normalize_barcode <- function(x) {
  x <- as.character(x); x[is.na(x)] <- ""; x <- toupper(x)
  x <- gsub("[._]", "-", x); x <- gsub("\\s+", "", x); trimws(x)
}

.kmt2c_get_sample_type <- function(bar16) {
  code <- as.numeric(substr(bar16, 14, 15))
  if (is.na(code)) return(NA)
  if (code >= 1  && code <= 9 ) return("Tumor")
  if (code >= 10 && code <= 19) return("Normal")
  NA
}

.kmt2c_build_annot_map <- function(annot_dir) {
  files <- list.files(annot_dir,pattern="[.]csv$",full.names=TRUE)
  stopifnot(length(files)>0)
  annot_map <- list()
  for (f in files) {
    code <- tools::file_path_sans_ext(basename(f))
    dat <- fread(f,data.table=FALSE)
    stopifnot(all(c("ID","Group") %in% names(dat)),all(dat$Group %in% c("MUT","WT")))
    clean_dat <- data.frame(ID=.kmt2c_normalize_barcode(dat$ID),Status=dat$Group)
    map_env <- new.env()
    for (i in seq_len(nrow(clean_dat))) {
      id <- clean_dat$ID[i]; st <- clean_dat$Status[i]
      if (is.na(st) || st == "") next
      keys <- unique(na.omit(c(id, substr(id,1,16), substr(id,1,15), substr(id,1,12))))
      for (k in keys) assign(k, st, envir = map_env)
    }
    annot_map[[code]] <- map_env
    cat(sprintf("    已加载 %s: %d 个样本\n", code, nrow(clean_dat)))
  }
  annot_map
}

.kmt2c_find_meth_file <- function(cdir) file.path(cdir,"beta.tsv")

.kmt2c_load_avg_beta <- function(cdir, clean_probes, normalize_cols = FALSE) {
  mf <- .kmt2c_find_meth_file(cdir); if (is.null(mf)) return(NULL)
  meth_dt <- tryCatch(fread(mf, header = TRUE, data.table = FALSE), error = function(e) NULL)
  if (is.null(meth_dt)) return(NULL)
  rownames(meth_dt) <- meth_dt[, 1]; meth_dt <- meth_dt[, -1]
  colnames(meth_dt) <- if (normalize_cols) .kmt2c_normalize_barcode(colnames(meth_dt)) else substr(colnames(meth_dt), 1, 16)
  common_probes <- intersect(rownames(meth_dt), clean_probes)
  if (length(common_probes) == 0) return(NULL)
  sub_mat <- as.matrix(meth_dt[common_probes, , drop = FALSE])
  avg_beta <- colMeans(sub_mat, na.rm = TRUE)
  rm(meth_dt, sub_mat); gc(verbose = FALSE)
  avg_beta
}

.kmt2c_list_cancer_dirs <- function(root_dir) {
  dirs <- list.dirs(root_dir, full.names = TRUE, recursive = FALSE)
  dirs <- dirs[file.exists(file.path(dirs,"beta.tsv"))]
  if (length(dirs) == 0) stop("未找到甲基化数据文件夹!")
  dirs
}

.kmt2c_sig_stars <- function(p) {
  dplyr::case_when(is.na(p) ~ "ns", p <= 0.0001 ~ "****", p <= 0.001 ~ "***",
                   p <= 0.01 ~ "**", p <= 0.05 ~ "*", TRUE ~ "ns")
}

.kmt2c_rename_cancers <- function(cancer_vec) {
  recode_map <- c("COADREAD" = "CRC")
  ifelse(cancer_vec %in% names(recode_map), recode_map[cancer_vec], cancer_vec)
}

compute_1f <- function(root_dir) {
  .kmt2c_load_deps()
  cat("\n========== 计算 1F 数据: Tumor vs Normal ==========\n")
  clean_probes <- .kmt2c_get_clean_probes()
  cancer_dirs  <- .kmt2c_list_cancer_dirs(root_dir)
  final_df <- data.frame(); stats_df <- data.frame()
  for (cdir in cancer_dirs) {
    cancer_code <- basename(cdir)
    cat(sprintf("处理 %-10s", cancer_code))
    avg_beta <- .kmt2c_load_avg_beta(cdir, clean_probes, normalize_cols = FALSE)
    if (is.null(avg_beta)) { cat(" -> [跳过]\n"); next }
    tmp_df <- data.frame(Cancer = cancer_code, Sample = names(avg_beta),
                         Type = sapply(names(avg_beta), .kmt2c_get_sample_type),
                         Beta = as.numeric(avg_beta), stringsAsFactors = FALSE) %>%
      dplyr::filter(Type %in% c("Tumor", "Normal"))
    n_norm <- sum(tmp_df$Type == "Normal"); n_tum <- sum(tmp_df$Type == "Tumor"); p_val <- NA
    if (n_norm >= 3 && n_tum >= 3) {
      res <- tryCatch(wilcox.test(Beta ~ Type, data = tmp_df), error = function(e) NULL)
      if (!is.null(res)) p_val <- res$p.value
    }
    if (nrow(tmp_df) > 0) {
      final_df <- rbind(final_df, tmp_df)
      stats_df <- rbind(stats_df, data.frame(Cancer = cancer_code, P_Value = p_val, N_Normal = n_norm, N_Tumor = n_tum))
      cat(sprintf(" -> N=%d, T=%d, P=%.2e\n", n_norm, n_tum, ifelse(is.na(p_val), 1, p_val)))
    } else cat(" -> [跳过]\n")
  }
  if (nrow(final_df) == 0) stop("1F: 没有任何数据!")
  final_df$Cancer <- .kmt2c_rename_cancers(final_df$Cancer)
  stats_df$Cancer <- .kmt2c_rename_cancers(stats_df$Cancer)
  list(data = final_df, stats = stats_df)
}

compute_1g <- function(root_dir, annot_dir = NULL) {
  .kmt2c_load_deps()
  if (is.null(annot_dir)) annot_dir <- file.path(root_dir, "annot")
  cat("\n========== 计算 1G 数据: MUT vs WT ==========\n")
  clean_probes <- .kmt2c_get_clean_probes()
  annot_map    <- .kmt2c_build_annot_map(annot_dir)
  cancer_dirs  <- .kmt2c_list_cancer_dirs(root_dir)
  all_df <- data.frame(); pval_df <- data.frame()
  for (cdir in cancer_dirs) {
    cancer_code <- basename(cdir)
    cat(sprintf("处理 %-10s", cancer_code))
    avg_beta <- .kmt2c_load_avg_beta(cdir, clean_probes, normalize_cols = TRUE)
    if (is.null(avg_beta)) { cat(" -> [跳过]\n"); next }
    target_env <- annot_map[[cancer_code]]
    if (is.null(target_env)) {
      hits <- grep(paste0("^", cancer_code, "$"), names(annot_map), ignore.case = TRUE)
      if (length(hits) > 0) target_env <- annot_map[[hits[1]]]
    }
    if (is.null(target_env)) { cat(" -> [跳过] 无注释\n"); next }
    samples <- names(avg_beta)
    status_vec <- sapply(samples, function(x) {
      keys <- c(x, substr(x,1,16), substr(x,1,15), substr(x,1,12))
      for (k in keys) if (exists(k, envir = target_env)) return(get(k, envir = target_env))
      NA_character_
    })
    curr_df <- data.frame(Cancer = cancer_code, Sample = samples,
                          KMT2C_status = status_vec, Beta_KMT2C = as.numeric(avg_beta),
                          stringsAsFactors = FALSE) %>%
      dplyr::filter(KMT2C_status %in% c("MUT", "WT"))
    n_mut <- sum(curr_df$KMT2C_status == "MUT"); n_wt <- sum(curr_df$KMT2C_status == "WT"); p_val <- NA
    if (n_mut >= 3 && n_wt >= 3) {
      res <- tryCatch(wilcox.test(Beta_KMT2C ~ KMT2C_status, data = curr_df), error = function(e) NULL)
      if (!is.null(res)) p_val <- res$p.value
    }
    if (nrow(curr_df) > 0) {
      all_df <- rbind(all_df, curr_df)
      pval_df <- rbind(pval_df, data.frame(Cancer = cancer_code, P.Value = p_val,
                                           N_Mut = n_mut, N_WT = n_wt))
      cat(sprintf(" -> MUT=%d, WT=%d, P=%.2e\n", n_mut, n_wt, ifelse(is.na(p_val), 1, p_val)))
    } else cat(" -> [跳过]\n")
  }
  if (nrow(all_df) == 0) stop("1G: 没有任何数据!")
  all_df$Cancer  <- .kmt2c_rename_cancers(all_df$Cancer)
  pval_df$Cancer <- .kmt2c_rename_cancers(pval_df$Cancer)
  list(data = all_df, stats = pval_df)
}

compute_1h <- function(root_dir, annot_dir = NULL,
                       min_mut = 2, min_wt = 5,
                       exclude_cancers = character(0)) {
  .kmt2c_load_deps()
  if (is.null(annot_dir)) annot_dir <- file.path(root_dir, "annot")
  cat("\n========== 计算 1H 数据: Correlation ==========\n")
  clean_probes <- .kmt2c_get_clean_probes()
  annot_map    <- .kmt2c_build_annot_map(annot_dir)
  cancer_dirs  <- .kmt2c_list_cancer_dirs(root_dir)
  cor_res_df <- data.frame()
  for (cdir in cancer_dirs) {
    cancer_code <- basename(cdir)
    cat(sprintf("处理 %-10s", cancer_code))
    if (cancer_code %in% exclude_cancers) { cat(" -> [跳过] exclude_cancers\n"); next }
    avg_beta <- .kmt2c_load_avg_beta(cdir, clean_probes, normalize_cols = TRUE)
    if (is.null(avg_beta)) { cat(" -> [跳过]\n"); next }
    target_env <- annot_map[[cancer_code]]
    if (is.null(target_env)) {
      hits <- grep(paste0("^", cancer_code, "$"), names(annot_map), ignore.case = TRUE)
      if (length(hits) > 0) target_env <- annot_map[[hits[1]]]
    }
    if (is.null(target_env)) { cat(" -> [跳过] 无注释\n"); next }
    samples <- names(avg_beta)
    status_vec <- sapply(samples, function(x) {
      keys <- c(x, substr(x,1,16), substr(x,1,15), substr(x,1,12))
      for (k in keys) if (exists(k, envir = target_env)) return(get(k, envir = target_env))
      NA_character_
    })
    curr_df <- data.frame(Sample = samples, Status = status_vec,
                          Beta = as.numeric(avg_beta), stringsAsFactors = FALSE) %>%
      dplyr::filter(Status %in% c("MUT", "WT"))
    n_mut <- sum(curr_df$Status == "MUT"); n_wt <- sum(curr_df$Status == "WT")
    if (n_mut >= min_mut && n_wt >= min_wt) {
      curr_df$Status_Num <- ifelse(curr_df$Status == "MUT", 1, 0)
      res <- tryCatch(cor.test(curr_df$Status_Num, curr_df$Beta, method = "spearman"), error = function(e) NULL)
      if (!is.null(res)) {
        cor_res_df <- rbind(cor_res_df, data.frame(Cancer = cancer_code, Rho = res$estimate,
                                                   P_Value = res$p.value, N_Mut = n_mut,
                                                   N_Total = n_mut + n_wt, stringsAsFactors = FALSE))
        cat(sprintf(" -> Rho=%.2f, P=%.2e\n", res$estimate, res$p.value))
      }
    } else cat(sprintf(" -> [跳过] (MUT=%d, WT=%d; 门槛 MUT>=%d, WT>=%d)\n", n_mut, n_wt, min_mut, min_wt))
  }
  if (nrow(cor_res_df) == 0) stop("1H: 没有任何数据!")
  cor_res_df$Cancer <- .kmt2c_rename_cancers(cor_res_df$Cancer)
  cat(sprintf(">>> 1H 全集共 %d 个癌种（20 个的过滤在画图层做）\n", nrow(cor_res_df)))
  list(data = cor_res_df)
}

saved_1f <- compute_1f(ROOT_DIR)
saved_1g <- compute_1g(ROOT_DIR)
saved_1h <- compute_1h(ROOT_DIR)


FS_BASE        <- 20
FS_AXIS_X      <- 20
FS_AXIS_Y      <- 20
FS_AXIS_TITLE  <- 20
FS_SIGNIF      <- 8
FS_LEGEND_TIT  <- 18
FS_LEGEND_TXT  <- 18
PT_SIZE        <- 0.7
BOX_LWD        <- 0.6

PALETTE <- list(
  group_colors  = c("WT" = "#A8B5C4", "MUT" = "#D4A04C"),
  sample_colors = c("Normal" = "#7CA982", "Tumor" = "#9B3D3D"),
  font_family   = "Arial"
)

EXCLUDE_CANCERS <- c("LAML")
MIN_PER_GROUP <- cfg$figure1_fig1f_h_min_per_group
USE_BH          <- FALSE

APPLY_EXCL_1F <- FALSE
APPLY_EXCL_1G <- FALSE

library(ggplot2); library(dplyr)

meth_theme <- function() {
  theme_classic(base_size = FS_BASE, base_family = PALETTE$font_family) +
    theme(
      text         = element_text(family = PALETTE$font_family, face = "bold"),
      axis.text.x  = element_text(face = "bold", size = FS_AXIS_X, color = "black"),
      axis.text.y  = element_text(face = "bold", size = FS_AXIS_Y, color = "black"),
      axis.title   = element_text(face = "bold", size = FS_AXIS_TITLE),
      axis.line    = element_line(linewidth = 0.5, color = "black"),
      axis.ticks   = element_line(linewidth = 0.4, color = "black"),
      legend.position = "top",
      legend.title = element_text(face = "bold", size = FS_LEGEND_TIT),
      legend.text  = element_text(face = "bold", size = FS_LEGEND_TXT)
    )
}
sig_stars <- function(p) dplyr::case_when(is.na(p)~"ns", p<=0.0001~"****", p<=0.001~"***",
                                          p<=0.01~"**", p<=0.05~"*", TRUE~"ns")

{
  final_df <- saved_1f$data; stats_df <- saved_1f$stats
  if (APPLY_EXCL_1F) {
    final_df <- final_df %>% filter(!Cancer %in% EXCLUDE_CANCERS)
    stats_df <- stats_df %>% filter(!Cancer %in% EXCLUDE_CANCERS)
  }
  plot_data <- final_df %>% inner_join(stats_df, by = "Cancer") %>% filter(!is.na(P_Value)) %>%
    group_by(Cancer) %>%
    mutate(Y_Max = max(Beta, na.rm = TRUE) * 1.05, Significance = sig_stars(P_Value),
           Label = factor(Type, levels = c("Normal", "Tumor"))) %>% ungroup()
  anno_data <- plot_data %>% distinct(Cancer, Y_Max, Significance)

  n_1f <- n_distinct(plot_data$Cancer)
  cat(sprintf("\n>>> 1F 图上癌种: %d 个", n_1f))
  cat(if ("LAML" %in% plot_data$Cancer) "  ⚠ 含 LAML\n" else "\n")

  p1f <- ggplot(plot_data, aes(x = Cancer, y = Beta, fill = Label)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.85, width = 0.6, position = position_dodge(0.75),
                 color = "black", linewidth = BOX_LWD) +
    geom_point(aes(color = Label), position = position_dodge(width = 0.75),
                size = PT_SIZE, alpha = 0.55) +
    geom_text(data = anno_data, aes(x = Cancer, y = Y_Max, label = Significance),
              inherit.aes = FALSE, size = FS_SIGNIF, fontface = "bold",
              family = PALETTE$font_family, color = "black") +
    scale_fill_manual(values = PALETTE$sample_colors, name = "Sample Type") +
    scale_color_manual(values = PALETTE$sample_colors, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.10))) +
    labs(x = NULL, y = "Mean Beta Value (Promoter)") +
    meth_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = FS_AXIS_X, color = "black"))
  ggsave(file.path(OUT_DIR, "Figure1F_Methylation_Boxplot_Template.png"), p1f, width = 16, height = 8, dpi=cfg$render_dpi, bg = "white")
  ggsave(file.path(OUT_DIR, "Figure1F_Methylation_Boxplot_Template.pdf"), p1f, width = 16, height = 8, device = cairo_pdf, bg = "white")
  ggsave(file.path(OUT_DIR, "Figure1F_Methylation_Boxplot_Template.tiff"), p1f, width = 16, height = 8, dpi = cfg$render_dpi, device = "tiff", compression = "lzw", bg = "white")
  cat("✓ 1F 已画\n")
}

{
  all_df <- saved_1g$data; pval_df <- saved_1g$stats
  if (APPLY_EXCL_1G) {
    all_df  <- all_df  %>% filter(!Cancer %in% EXCLUDE_CANCERS)
    pval_df <- pval_df %>% filter(!Cancer %in% EXCLUDE_CANCERS)
  }
  plot_df <- all_df %>% inner_join(pval_df, by = "Cancer") %>% filter(!is.na(P.Value)) %>%
    group_by(Cancer) %>%
    mutate(y_pos = max(Beta_KMT2C, na.rm = TRUE) * 1.05, p_star = sig_stars(P.Value),
           Label = factor(KMT2C_status, levels = c("WT", "MUT"))) %>% ungroup()
  anno_df <- plot_df %>% distinct(Cancer, y_pos, p_star)

  cancers_1g <- sort(unique(plot_df$Cancer))
  cat(sprintf("\n>>> 1G 图上癌种: %d 个\n", length(cancers_1g)))
  cat(">>>   ", paste(cancers_1g, collapse = ", "), "\n")
  if ("LAML" %in% cancers_1g)
    cat(">>> ⚠ 1G 含 LAML —— §7 的 'LAML was excluded' 在 1G 上不成立，考虑把 APPLY_EXCL_1G 改 TRUE\n")

  p1g <- ggplot(plot_df, aes(x = Cancer, y = Beta_KMT2C, fill = Label)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.85, width = 0.6, position = position_dodge(0.75),
                 color = "black", linewidth = BOX_LWD) +
    geom_point(aes(color = Label), position = position_dodge(width = 0.75),
                size = PT_SIZE, alpha = 0.55) +
    geom_text(data = anno_df, aes(x = Cancer, y = y_pos, label = p_star),
              inherit.aes = FALSE, size = FS_SIGNIF, fontface = "bold",
              family = PALETTE$font_family, color = "black") +
    scale_fill_manual(values = PALETTE$group_colors, name = "KMT2C Status") +
    scale_color_manual(values = PALETTE$group_colors, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.10))) +
    labs(y = "Mean Beta Value (Promoter)", x = NULL) +
    meth_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = FS_AXIS_X, color = "black"))
  ggsave(file.path(OUT_DIR, "PanCancer_KMT2C_Promoter_MutVsWT_QC.png"), p1g, width = 16, height = 8, dpi=cfg$render_dpi, bg = "white")
  ggsave(file.path(OUT_DIR, "PanCancer_KMT2C_Promoter_MutVsWT_QC.pdf"), p1g, width = 16, height = 8, device = cairo_pdf, bg = "white")
  ggsave(file.path(OUT_DIR, "PanCancer_KMT2C_Promoter_MutVsWT_QC.tiff"), p1g, width = 16, height = 8, dpi = cfg$render_dpi, device = "tiff", compression = "lzw", bg = "white")
  cat("✓ 1G 已画\n")
}

{
  H_CANCER     <- 22
  H_RHO_AXIS   <- 22
  H_AXIS_TITLE <- 26
  H_SIGNIF     <- 10
  H_LEGEND_TIT <- 22
  H_LEGEND_TXT <- 20
  H_BAR_LWD    <- 0.6
  H_LEGEND_X   <- 0.78
  H_LEGEND_Y   <- 0.12
  H_LEGEND_KEY <- 0.6
  H_WIDTH      <- 14
  H_HEIGHT     <- 13

  cor_raw <- saved_1h$data %>% mutate(N_WT = N_Total - N_Mut)
  cat(sprintf("\n>>> 1H 全集: %d 个癌种\n", nrow(cor_raw)))

  cor_keep <- cor_raw %>%
    filter(!Cancer %in% EXCLUDE_CANCERS, N_Mut >= MIN_PER_GROUP, N_WT >= MIN_PER_GROUP)

  drop_lst <- cor_raw %>%
    anti_join(cor_keep, by = "Cancer") %>%
    mutate(Reason = case_when(
      Cancer %in% EXCLUDE_CANCERS ~ "excluded per Methods §7 (non-solid)",
      N_Mut < MIN_PER_GROUP       ~ sprintf("MUT=%d < %d", N_Mut, MIN_PER_GROUP),
      N_WT  < MIN_PER_GROUP       ~ sprintf("WT=%d < %d",  N_WT,  MIN_PER_GROUP),
      TRUE ~ "?")) %>%
    arrange(Reason, Cancer)

  cat(sprintf(">>> 1H 过滤后: %d 个癌种", nrow(cor_keep)))
  cat(if (nrow(cor_keep) == 20) "  ✓ 与图注 20 一致\n" else "  ⚠ 不等于 20，见下方剔除清单\n")
  if (nrow(drop_lst) > 0) {
    cat(">>> 被剔除:\n")
    print(drop_lst %>% select(Cancer, N_Mut, N_WT, Reason), row.names = FALSE)
  }

  if (exists("cancers_1g")) {
    cancers_1g_solid <- setdiff(cancers_1g, EXCLUDE_CANCERS)
    only_1h <- setdiff(cor_keep$Cancer, cancers_1g_solid)
    only_1g <- setdiff(cancers_1g_solid, cor_keep$Cancer)
    if (length(only_1h) == 0 && length(only_1g) == 0) {
      cat(">>> ✓ 1H 与 1G（排 LAML 后）癌种集合完全一致\n")
    } else {
      if (length(only_1h)) cat(">>> ⚠ 仅 1H 有: ", paste(only_1h, collapse = ", "), "\n")
      if (length(only_1g)) cat(">>> ⚠ 仅 1G 有: ", paste(only_1g, collapse = ", "), "\n")
    }
  }

  if (USE_BH) {
    cor_keep <- cor_keep %>% mutate(Q_Value = p.adjust(P_Value, method = "BH"))
    cat(">>> ⚠ 星号基于 BH 校正后的 q 值（n =", nrow(cor_keep), "个检验），需同步 §7 与图注表述\n")
  } else {
    cor_keep <- cor_keep %>% mutate(Q_Value = P_Value)
  }

  plot_df_1h <- cor_keep %>%
    mutate(Significance = sig_stars(Q_Value),
           Direction  = ifelse(Rho > 0, "Hyper in MUT", "Hypo in MUT"),
           Label_Text = paste0(Cancer, " (MUT=", N_Mut, ", N=", N_Total, ")")) %>%
    arrange(Rho) %>% mutate(Cancer = factor(Cancer, levels = Cancer))

  dir_colors <- c("Hyper in MUT" = unname(PALETTE$group_colors["MUT"]),
                  "Hypo in MUT"  = unname(PALETTE$group_colors["WT"]))

  rng  <- range(plot_df_1h$Rho, na.rm = TRUE)
  pad  <- max(diff(rng) * 0.28, 0.03)
  y_lo <- min(rng[1] - pad, 0)
  y_hi <- max(rng[2] + pad, 0)

  p1h <- ggplot(plot_df_1h, aes(x = Cancer, y = Rho, fill = Direction)) +
    geom_bar(stat = "identity", color = "black", width = 0.7, linewidth = H_BAR_LWD) +
    coord_flip() +
    geom_text(aes(y = ifelse(Rho > 0, Rho + 0.015, Rho - 0.015), label = Significance,
                  hjust = ifelse(Rho > 0, 0, 1)),
              size = H_SIGNIF, vjust = 0.5, fontface = "bold",
              family = PALETTE$font_family, color = "black") +
    scale_fill_manual(values = dir_colors, name = "KMT2C methylation") +
    labs(x = NULL, y = "Spearman Correlation Coefficient (Rho)") +
    scale_y_continuous(limits = c(y_lo, y_hi)) +
    scale_x_discrete(labels = setNames(plot_df_1h$Label_Text, plot_df_1h$Cancer)) +
    theme_classic(base_size = 14, base_family = PALETTE$font_family) +
    theme(
      text         = element_text(family = PALETTE$font_family, face = "bold"),
      axis.text.y  = element_text(face = "bold", size = H_CANCER, color = "black"),
      axis.text.x  = element_text(face = "bold", size = H_RHO_AXIS, color = "black"),
      axis.title.x = element_text(face = "bold", size = H_AXIS_TITLE),
      axis.line    = element_line(linewidth = 0.5, color = "black"),
      axis.ticks   = element_line(linewidth = 0.4, color = "black"),
      legend.position   = c(H_LEGEND_X, H_LEGEND_Y),
      legend.background = element_rect(fill = "grey97", color = "grey80", linewidth = 0.3),
      legend.title      = element_text(face = "bold", size = H_LEGEND_TIT),
      legend.text       = element_text(face = "bold", size = H_LEGEND_TXT),
      legend.key.size   = grid::unit(H_LEGEND_KEY, "cm")
    )

  ggsave(file.path(OUT_DIR, "PanCancer_KMT2C_Correlation_QC_20cancers.png"), p1h,
         width = H_WIDTH, height = H_HEIGHT, dpi=cfg$render_dpi, bg = "white")
  ggsave(file.path(OUT_DIR, "PanCancer_KMT2C_Correlation_QC_20cancers.pdf"), p1h,
         width = H_WIDTH, height = H_HEIGHT, device = cairo_pdf, bg = "white")
  ggsave(file.path(OUT_DIR, "PanCancer_KMT2C_Correlation_QC_20cancers.tiff"), p1h,
         width = H_WIDTH, height = H_HEIGHT, dpi = cfg$render_dpi, device = "tiff", compression = "lzw", bg = "white")

  write.csv(cor_keep %>% select(Cancer, N_Mut, N_WT, N_Total, Rho, P_Value, Q_Value) %>% arrange(Rho),
            file.path(OUT_DIR, "Figure1H_included_cancers.csv"), row.names = FALSE)
  write.csv(cor_raw %>% left_join(drop_lst %>% select(Cancer, Reason), by = "Cancer") %>%
              mutate(Included = is.na(Reason)) %>% arrange(desc(Included), Cancer),
            file.path(OUT_DIR, "Figure1H_all26_with_exclusion_reason.csv"), row.names = FALSE)

  cat(sprintf("✓ 1H 已画（%d 个癌种）；清单已存 Figure1H_included_cancers.csv + Figure1H_all26_with_exclusion_reason.csv\n",
              nrow(plot_df_1h)))
}
