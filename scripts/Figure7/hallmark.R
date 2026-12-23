source("scripts/annotations.R", local=TRUE)

library(clusterProfiler)
library(ggplot2)
library(dplyr)
library(readxl)
library(enrichplot)

t_fp <- "data/F7/t.csv"

in_fp    <- "data/F7/RNA.xlsx"
out_dir  <- "results/F7"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

ONLY_SIG <- FALSE
FIG_W    <- 10
FIG_H    <- 12

SZ_bar_base   <- 14
SZ_axis_x     <- 12
SZ_axis_y     <- 16
SZ_axis_title <- 14
SZ_signif     <- 6
SZ_legend     <- 12
SZ_curve_base <- 14

exclude_pathways <- study_values("Figure7/hallmark.R", "exclude_pathways")

gsea_curve_ids <- study_values("Figure7/hallmark.R", "gsea_curve_ids")

highlight_pathways <- study_values("Figure7/hallmark.R", "highlight_pathways")

nes_colors     <- c("Down" = "#5B8FA8", "Up" = "#C26B51")
plot_font_family <- "Arial"

if (file.exists(t_fp)) {
  hs <- read.csv("data/hallmark.csv",stringsAsFactors=FALSE)
  stopifnot(nrow(hs)>0, all(c("gs_name","gene_symbol") %in% names(hs)))
  gs_col  <- intersect("gs_name", colnames(hs))[1]
  sym_col <- intersect("gene_symbol", colnames(hs))[1]
  if (is.na(sym_col)) sym_col <- grep("symbol", colnames(hs), ignore.case=TRUE, value=TRUE)[1]
  term2gene <- as.data.frame(hs)[, c(gs_col, sym_col)]
  colnames(term2gene) <- c("term","gene")

  cat("    读取转录组数据...\n")
  df <- as.data.frame(read_excel(in_fp))
  stats_in <- read.csv(t_fp, stringsAsFactors = FALSE)
  stopifnot(all(c("gene_id", "t") %in% names(stats_in)), !anyDuplicated(stats_in$gene_id),
            !anyNA(stats_in$gene_id), is.numeric(stats_in$t), !anyDuplicated(df$gene_id))
  nc <- grep("^FPKM[.]HCT116NC[0-9]+$",names(df),value=TRUE)
  stopifnot(length(nc)>0)
  df$NC_mean <- rowMeans(df[,nc,drop=FALSE],na.rm=TRUE)
  df <- df[df$NC_mean >= cfg$min_nc_fpkm, ]
  gl <- stats_in$t[match(df$gene_id, stats_in$gene_id)]
  stopifnot(length(gl) > 0, all(is.finite(gl)))
  names(gl) <- df$gene_name
  gl <- gl[!is.na(names(gl)) & names(gl)!="" & !is.na(gl)]
  gl <- gl[!duplicated(names(gl))]; gl <- sort(gl, decreasing=TRUE)
  cat(sprintf("    GSEA基因数: %d\n", length(gl)))

  set.seed(cfg$gsea_seed)
  res <- GSEA(geneList=gl, TERM2GENE=term2gene, pvalueCutoff=1,
              minGSSize=cfg$gsea_min, maxGSSize=cfg$gsea_max, verbose=FALSE)

  tab <- as.data.frame(res)
} else {
  message("Plotting the supplied enrichment summary only. No GSEA refit.")
  tab <- read.csv("data/F7/Hallmark.csv", stringsAsFactors = FALSE)
}

res_df <- tab %>%
  mutate(Description   = gsub("_"," ", gsub("^HALLMARK_","", ID)),
         GeneRatio_num = setSize/max(setSize),
         signif = case_when(p.adjust<0.001~"***", p.adjust<0.01~"**",
                            p.adjust<0.05~"*", TRUE~"")) %>%
  filter(!(Description %in% exclude_pathways))
cat(sprintf("    剔除无关通路后剩: %d\n", nrow(res_df)))

if (ONLY_SIG) {
  plot_df <- res_df %>% filter(p.adjust < 0.05)
} else {
  top_up <- res_df %>% filter(NES > 0) %>% slice_max(NES, n = 10)
  top_dn <- res_df %>% filter(NES < 0) %>% slice_min(NES, n = 10)
  plot_df <- bind_rows(top_up, top_dn)
}
plot_df <- plot_df %>% arrange(NES)
plot_df$Description <- factor(plot_df$Description, levels=plot_df$Description)
cat(sprintf("    展示通路数: %d (上调 %d + 下调 %d)\n",
            nrow(plot_df), sum(plot_df$NES>0), sum(plot_df$NES<0)))

ylab_cols <- ifelse(levels(plot_df$Description) %in% highlight_pathways, "red", "black")

if (!requireNamespace("ragg", quietly=TRUE)) stop("Missing R package(s): ", paste("ragg", collapse = ", "), call. = FALSE)

save_fig <- function(plot_obj, name, w=FIG_W, h=FIG_H) {
  pdf_path  <- file.path(out_dir, paste0(name, ".pdf"))
  tiff_path <- file.path(out_dir, paste0(name, ".tiff"))
  png_path  <- file.path(out_dir, paste0(name, ".png"))

  cairo_pdf(pdf_path, width=w, height=h, family=plot_font_family, bg="white")
  print(plot_obj); dev.off()

  ragg::agg_tiff(tiff_path, width=w, height=h, units="in", res=cfg$render_dpi,
                 background="white", compression="lzw")
  print(plot_obj); dev.off()

  ragg::agg_png(png_path, width=w, height=h, units="in", res=cfg$render_dpi, background="white")
  print(plot_obj); dev.off()

  cat(sprintf("   %s  →  PDF + TIFF + PNG 已存\n", name))
}

p_bar <- ggplot(plot_df, aes(x=NES, y=Description, fill=NES)) +
  geom_col(width=0.7, color="black", linewidth=0.3) +
  geom_vline(xintercept=0, color="black", linewidth=0.4) +
  geom_text(aes(label=signif, hjust=ifelse(NES>0,-0.2,1.2)),
            fontface="bold", size=SZ_signif, family=plot_font_family) +
  scale_fill_gradient2(low=unname(nes_colors["Down"]), mid="white",
                       high=unname(nes_colors["Up"]), midpoint=0, name="NES") +
  labs(title=NULL,
       x="NES  (← siBRD2 down | siBRD2 up →)", y=NULL) +
  theme_bw(base_size=SZ_bar_base, base_family=plot_font_family) +
  theme(text=element_text(family=plot_font_family, face="bold"),
        panel.grid.minor=element_blank(), panel.grid.major.y=element_blank(),
        panel.border=element_rect(color="black", fill=NA, linewidth=0.6),
        axis.text.x=element_text(face="bold", color="black", size=SZ_axis_x),
        axis.text.y=element_text(face="bold", color=ylab_cols, size=SZ_axis_y),
        axis.title.x=element_text(face="bold", size=SZ_axis_title, margin=margin(t=8)),
        legend.text=element_text(face="bold", size=SZ_legend),
        legend.title=element_text(face="bold", size=SZ_legend),
        legend.position="right")

save_fig(p_bar, "HCT116_siBRD2_Hallmark_barplot")

if (file.exists(t_fp)) {
cat(">>> 画GSEA富集曲线...\n")
ids_have <- intersect(gsea_curve_ids, res@result$ID)
cat("    将画曲线的通路:", paste(ids_have, collapse=", "), "\n")

if (length(ids_have) >= 1) {

  for (id in ids_have) {
    nes_val  <- round(res@result$NES[res@result$ID==id], 2)
    line_col <- if (nes_val > 0) nes_colors["Up"] else nes_colors["Down"]
    p_curve  <- gseaplot2(res, geneSetID=id, title="",
                          color=unname(line_col), base_size=SZ_curve_base,
                          pvalue_table=FALSE)
    save_fig(p_curve, paste0("GSEA_curve_", gsub("HALLMARK_","",id)), w=7, h=5.5)
  }

  if (length(ids_have) >= 2) {
    p_pair <- gseaplot2(res, geneSetID=ids_have[1:2], title="",
                        color=c(unname(nes_colors["Down"]), unname(nes_colors["Up"]))[1:2],
                        base_size=SZ_curve_base, pvalue_table=TRUE)
    save_fig(p_pair, "GSEA_curve_PAIR", w=8, h=6)
  }
}

write.csv(res_df %>% arrange(desc(NES)) %>%
            select(ID, Description, NES, setSize, pvalue, p.adjust, signif),
          file.path(out_dir, "HCT116_siBRD2_Hallmark_GSEA_results.csv"), row.names=FALSE)

write.csv(as.data.frame(res)[, c("ID","setSize","enrichmentScore",
                                 "NES","pvalue","p.adjust","core_enrichment")],
          file = file.path(out_dir, "TableS_Hallmark_GSEA_full.csv"),
          row.names = FALSE)
}
