source("scripts/annotations.R", local=TRUE)

set.seed(cfg$fig3c_seed)
library(limma)
library(clusterProfiler)
library(enrichplot)

hs <- read.csv("data/hallmark.csv",stringsAsFactors=FALSE)
stopifnot(nrow(hs)>0, all(c("gs_name","gene_symbol") %in% names(hs)))
gs_col  <- intersect("gs_name", colnames(hs))[1]
sym_col <- intersect("gene_symbol", colnames(hs))[1]
if (is.na(sym_col)) sym_col <- grep("symbol", colnames(hs), ignore.case=TRUE, value=TRUE)[1]
term2gene <- as.data.frame(hs)[, c(gs_col, sym_col)]
colnames(term2gene) <- c("term","gene")

target_pathways <- study_values("Figure3/FIG3C.R", "target_pathways")
pretty_name <- c("HALLMARK_INTERFERON_GAMMA_RESPONSE" = "IFN-γ response",
                 "HALLMARK_E2F_TARGETS"               = "E2F targets")

data_dir <- "data/F3/groups"
out_dir  <- "results/F3"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

exp_paths <- list(
  CRC  = "data/F3/CRC.rds",
  UCEC = "data/F3/UCEC.rds"
)
for (cc in names(exp_paths)) cat(cc, "存在:", file.exists(exp_paths[[cc]]), "\n")

lofwt_files <- c("UCEC_MSI.csv", "UCEC_MSS.csv",
                 "CRC_MSI.csv",  "CRC_MSS.csv")

for (f_name in lofwt_files) {
  cancer_type <- ifelse(grepl("CRC", f_name), "CRC", "UCEC")
  cohort_tag  <- ifelse(grepl("MSI", f_name), "MSI", "MSS")
  out_prefix  <- paste0(cancer_type, "_", cohort_tag)
  cat("\n>>> 处理:", out_prefix, "\n")

  group_df <- read.csv(file.path(data_dir, f_name), stringsAsFactors = FALSE)
  stopifnot(all(c("ID","Group") %in% names(group_df)),all(group_df$Group %in% c("WT","LOF")),!anyDuplicated(group_df$ID))
  exp_data <- readRDS(exp_paths[[cancer_type]])
  LOF_samples <- intersect(group_df$ID[group_df$Group == "LOF"], colnames(exp_data))
  WT_samples  <- intersect(group_df$ID[group_df$Group == "WT"],  colnames(exp_data))
  expr <- as.matrix(exp_data[, c(LOF_samples, WT_samples)])
  if (any(duplicated(rownames(expr)))) expr <- limma::avereps(expr)
  group <- factor(ifelse(colnames(expr) %in% LOF_samples, "LOF", "WT"), levels = c("WT","LOF"))
  design <- model.matrix(~ group)
  stopifnot(length(LOF_samples) > 1, length(WT_samples) > 1, all(is.finite(expr)))
  fit <- limma::eBayes(limma::lmFit(expr, design), trend = TRUE)

  statistic <- fit$t[, "groupLOF"]
  geneList <- statistic[order(-statistic, names(statistic), method="radix")]

  kk <- clusterProfiler::GSEA(geneList = geneList, TERM2GENE = term2gene,
                              pvalueCutoff = 1, seed = TRUE, verbose = FALSE)
  kkTab <- as.data.frame(kk)
  present_targets <- intersect(target_pathways, kkTab$ID)
  if (length(present_targets) == 0) { cat("   无目标通路,跳过\n"); next }

  plot_data <- data.frame()
  for (pid in present_targets) {
    tmp <- enrichplot:::gsInfo(kk, pid)
    tmp$Pathway <- pretty_name[pid]
    plot_data <- rbind(plot_data, tmp)
  }
  plot_data$Pathway <- factor(plot_data$Pathway, levels = pretty_name[present_targets])

  rank_idx <- seq_along(geneList)
  rank_df  <- data.frame(x = rank_idx, y = geneList[rank_idx])

  saveRDS(list(plot_data = plot_data,
               rank_df   = rank_df,
               cancer    = cancer_type,
               cohort    = cohort_tag,
               nes       = setNames(round(kkTab$NES[match(present_targets, kkTab$ID)], 2),
                                    pretty_name[present_targets]),
               padj      = setNames(signif(kkTab$p.adjust[match(present_targets, kkTab$ID)], 2),
                                    pretty_name[present_targets])),
          file = file.path(out_dir, paste0(out_prefix, "_plotdata.rds")))
  cat("   ✓ 已存画图数据:", out_prefix, "\n")
}
cat("\n>>> 分析完成,数据已存。之后只跑【脚本二】画图即可,不必再跑本脚本。\n")

library(ggplot2); library(cowplot)
if (!requireNamespace("ragg", quietly = TRUE)) stop("Missing R package(s): ", paste("ragg", collapse = ", "), call. = FALSE)
library(ragg)
plot_font_family <- "Arial"

SZ_title    <- 16
SZ_axis_lab <- 15
SZ_axis_num <- 13
SZ_legend   <- 13
LW_curve    <- 1.4
LW_hits     <- 0.6
FIG_W       <- 6
FIG_H       <- 7
H_es        <- 2.5
H_hits      <- 0.5
H_rank      <- 1.2
ES_YMIN     <- -0.35

curve_colors <- c("IFN-γ response" = "#C0504D", "E2F targets" = "#4F6D8C")
out_dir <- "results/F3"

rds_files <- list.files(out_dir, pattern = "_plotdata\\.rds$", full.names = TRUE)
cat("找到画图数据:", length(rds_files), "个\n")

for (rds in rds_files) {
  d <- readRDS(rds)
  plot_data <- d$plot_data; rank_df <- d$rank_df
  out_prefix <- paste0(d$cancer, "_", d$cohort)
  cat(">>> 画:", out_prefix, "\n")

  p_es <- ggplot(plot_data, aes(x = x, y = runningScore, color = Pathway)) +
    geom_line(linewidth = LW_curve) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    scale_color_manual(values = curve_colors) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.05))) +
    coord_cartesian(clip = "off") +
    labs(x = NULL, y = "Enrichment Score (ES)",
         title = paste0(d$cancer, " ", d$cohort)) +
    theme_classic(base_size = 12, base_family = plot_font_family) +
    theme(text = element_text(family=plot_font_family, face="bold"),
          plot.title   = element_text(face="bold", size=SZ_title, hjust=0.5),
          axis.title.y = element_text(face="bold", color="black", size=SZ_axis_lab),
          axis.text.y  = element_text(color="black", size=SZ_axis_num),
          axis.text.x  = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank(),
          legend.position = "top", legend.title = element_blank(),
          legend.text = element_text(size=SZ_legend, face="bold"),
          plot.margin = margin(t=10, r=15, b=0, l=12))

  hits_data <- plot_data[plot_data$position == 1, ]
  hits_data$PathwayNum <- as.integer(hits_data$Pathway)
  p_hits <- ggplot(hits_data, aes(color = Pathway)) +
    geom_segment(aes(x=x, xend=x, y=PathwayNum-0.45, yend=PathwayNum+0.45), linewidth=LW_hits) +
    scale_color_manual(values = curve_colors) +
    scale_y_continuous(expand = c(0,0)) +
    theme_classic() +
    theme(axis.line=element_blank(), axis.text=element_blank(), axis.ticks=element_blank(),
          axis.title=element_blank(), legend.position="none",
          plot.margin = margin(t=2, r=15, b=2, l=10))

  p_rank <- ggplot(rank_df, aes(x=x, y=y)) +
    geom_ribbon(aes(ymin=0, ymax=y), fill="grey75", color="grey50") +
    geom_hline(yintercept=0, linetype="dashed", color="black") +
    labs(x = "Rank in Ordered Dataset", y = "Ranked List Metric") +
    theme_classic(base_size=12, base_family=plot_font_family) +
    theme(text=element_text(family=plot_font_family, face="bold"),
          axis.title=element_text(face="bold", color="black", size=SZ_axis_lab),
          axis.text=element_text(color="black", size=SZ_axis_num),
          plot.margin = margin(t=0, r=15, b=10, l=10))

  p_final <- cowplot::plot_grid(p_es, p_hits, p_rank, ncol=1, align="v", axis="lr",
                                rel_heights = c(H_es, H_hits, H_rank))

  out_base  <- file.path(out_dir, paste0(out_prefix, "_GSEA_IFNg_E2F"))
  png_path  <- paste0(out_base, ".png")
  pdf_path  <- paste0(out_base, ".pdf")
  tiff_path <- paste0(out_base, ".tiff")


  ragg::agg_png(png_path, width=FIG_W, height=FIG_H, units="in", res=cfg$render_dpi, background="white")
  print(p_final); dev.off()


  cairo_pdf(pdf_path, width=FIG_W, height=FIG_H)
  print(p_final); dev.off()


  ragg::agg_tiff(tiff_path, width=FIG_W, height=FIG_H, units="in", res=cfg$render_dpi,
                 compression="lzw", background="white")
  print(p_final); dev.off()

  cat(sprintf("   PNG: %s | PDF: %s | TIFF: %s\n",
              ifelse(file.exists(png_path),  "OK", "FAIL"),
              ifelse(file.exists(pdf_path),  "OK", "FAIL"),
              ifelse(file.exists(tiff_path), "OK", "FAIL")))
}
cat("\n>>> 全部画完。\n")
