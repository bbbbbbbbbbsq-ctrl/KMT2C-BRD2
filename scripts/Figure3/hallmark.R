source("scripts/annotations.R", local=TRUE)

library(clusterProfiler)
library(ggplot2)
library(dplyr)
library(patchwork)

N_FINAL <- cfg$figure3_hallmark_n_final
SZ_TITLE      <- 17
SZ_AXIS_X     <- 15
SZ_AXIS_Y     <- 13
SZ_AXIS_TIT   <- 14
SZ_LEGEND_TIT <- 12
SZ_LEGEND_TXT <- 11
PT_RANGE_MIN  <- 3
PT_RANGE_MAX  <- 9
LEGEND_KEY    <- 0.55
LAYOUT_DIR    <- "v"
FIG_W         <- 8
FIG_H         <- 14

exclude_pathways <- study_values("Figure3/hallmark.R", "exclude_pathways")

group_colors <- c("WT" = "#5B8FA8", "LOF" = "#C26B51")
plot_font_family <- "Arial"

hs <- read.csv("data/hallmark.csv",stringsAsFactors=FALSE)
stopifnot(nrow(hs)>0, all(c("gs_name","gene_symbol") %in% names(hs)))
gs_col  <- intersect("gs_name", colnames(hs))[1]
sym_col <- intersect("gene_symbol", colnames(hs))[1]
if (is.na(sym_col)) sym_col <- grep("symbol", colnames(hs), ignore.case=TRUE, value=TRUE)[1]
term2gene <- as.data.frame(hs)[, c(gs_col, sym_col)]
colnames(term2gene) <- c("term","gene")

data_dir <- "data/F3/diff"
out_dir  <- "results/F3"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

resolve_diff_file <- function(cancer,status) file.path(data_dir,paste0(cancer,"_",status,".csv"))
paths <- list(
  CRC_MSI=resolve_diff_file("CRC","MSI"),  UCEC_MSI=resolve_diff_file("UCEC","MSI"),
  CRC_MSS=resolve_diff_file("CRC","MSS"),  UCEC_MSS=resolve_diff_file("UCEC","MSS")
)

run_hallmark_gsea <- function(fp, cohort_name) {
  if (is.na(fp) || !file.exists(fp)) return(NULL)
  ext <- tools::file_ext(fp)
  df <- if (tolower(ext)=="csv") read.csv(fp, check.names=FALSE) else read.table(fp, header=TRUE, sep="\t", check.names=FALSE)
  gene_col <- grep("^gene$|^symbol$", colnames(df), ignore.case=TRUE, value=TRUE)[1]
  stopifnot(!is.na(gene_col), "t" %in% names(df), is.numeric(df$t))
  gl <- df$t; names(gl) <- df[[gene_col]]
  gl <- gl[!is.na(names(gl)) & names(gl)!="" & !is.na(gl)]
  gl <- gl[!duplicated(names(gl))]; gl <- sort(gl, decreasing=TRUE)
  if (length(gl) < 50) return(NULL)
  set.seed(cfg$gsea_seed)
  res <- GSEA(geneList=gl, TERM2GENE=term2gene, pvalueCutoff=1, minGSSize=cfg$gsea_min, maxGSSize=cfg$gsea_max, verbose=FALSE)
  if (is.null(res) || nrow(as.data.frame(res))==0) return(NULL)
  as.data.frame(res) %>%
    mutate(Cohort=cohort_name, EnrichScore=NES,
           Description=gsub("_"," ",gsub("^HALLMARK_","",ID)),
           GeneRatio_num=setSize/max(setSize))
}

all_res <- list()
for (cancer in c("CRC","UCEC")) {
  msi <- run_hallmark_gsea(paths[[paste0(cancer,"_MSI")]], "MSI")
  mss <- run_hallmark_gsea(paths[[paste0(cancer,"_MSS")]], "MSS")
  comb <- bind_rows(msi, mss)
  if (!is.null(comb) && nrow(comb)>0) { comb$Cancer <- cancer; all_res[[cancer]] <- comb }
}

pick_pathways <- function(df, n_final, exclude) {
  df2 <- df %>% filter(!(Description %in% exclude))
  sig <- df2 %>% filter(p.adjust < 0.05)
  base <- if (nrow(sig) > 0) sig else df2
  base %>% group_by(Description) %>%
    summarise(maxAbsNES = max(abs(EnrichScore), na.rm=TRUE), .groups="drop") %>%
    arrange(desc(maxAbsNES)) %>% slice_head(n = n_final) %>% pull(Description)
}

build_plot <- function(cancer, show_legend = TRUE) {
  combined <- all_res[[cancer]]
  keep <- pick_pathways(combined, N_FINAL, exclude_pathways)
  plot_df <- combined %>% filter(Description %in% keep)

  order_logic <- plot_df %>% group_by(Description) %>%
    summarise(msi=sum(EnrichScore[Cohort=="MSI"],na.rm=TRUE),
              mss=sum(EnrichScore[Cohort=="MSS"],na.rm=TRUE), diff=msi-mss, .groups="drop") %>%
    arrange(diff) %>% pull(Description)
  plot_df$Description <- factor(plot_df$Description, levels=order_logic)
  present <- intersect(c("MSI","MSS"), unique(plot_df$Cohort))
  plot_df$Cohort <- factor(plot_df$Cohort, levels=present)

  p <- ggplot(plot_df, aes(x=Cohort, y=Description)) +
    geom_hline(aes(yintercept=Description), color="grey95", linewidth=0.5) +
    geom_point(aes(size=GeneRatio_num, fill=EnrichScore), shape=21, color="black", stroke=0.4) +
    scale_fill_gradient2(low=unname(group_colors["WT"]), mid="white", high=unname(group_colors["LOF"]),
                         midpoint=0, name="NES\n(LOF vs WT)") +
    scale_size_continuous(range=c(PT_RANGE_MIN, PT_RANGE_MAX),
                          name="Relative set size", limits=c(0,1)) +
    labs(title=paste0(cancer," (Hallmark)"), x="Microsatellite stratum", y=NULL) +
    theme_bw(base_size=13, base_family=plot_font_family) +
    theme(
      text             = element_text(family=plot_font_family, face="bold"),
      panel.grid       = element_blank(),
      panel.border     = element_rect(color="black", fill=NA, linewidth=0.6),
      plot.title       = element_text(face="bold", size=SZ_TITLE, hjust=0.5, margin=margin(b=8)),
      axis.text.x      = element_text(face="bold", color="black", size=SZ_AXIS_X),
      axis.text.y      = element_text(face="bold", color="black", size=SZ_AXIS_Y),
      axis.title.x     = element_text(face="bold", size=SZ_AXIS_TIT, margin=margin(t=8)),
      axis.ticks       = element_line(linewidth=0.4, color="black"),
      legend.title     = element_text(face="bold", size=SZ_LEGEND_TIT),
      legend.text      = element_text(face="bold", size=SZ_LEGEND_TXT),
      legend.position  = if (show_legend) "right" else "none",
      legend.key.size  = grid::unit(LEGEND_KEY, "cm"),
      plot.margin      = margin(10, 12, 10, 10)
    )
  p
}

p_ucec <- build_plot("UCEC", show_legend = TRUE)
p_crc  <- build_plot("CRC",  show_legend = TRUE)

if (LAYOUT_DIR == "v") {
  combined <- p_ucec / p_crc + plot_layout(heights = c(1, 1))
} else {
  combined <- p_ucec | p_crc + plot_layout(widths = c(1, 1))
}

out_base  <- file.path(out_dir, "Figure3CD_Hallmark_combined")
pdf_path  <- paste0(out_base, ".pdf")
tiff_path <- paste0(out_base, ".tiff")
png_path  <- paste0(out_base, ".png")

if (!requireNamespace("ragg", quietly=TRUE)) stop("Missing R package(s): ", paste("ragg", collapse = ", "), call. = FALSE)

cairo_pdf(pdf_path, width=FIG_W, height=FIG_H, family=plot_font_family, bg="white")
print(combined); dev.off()

ragg::agg_tiff(tiff_path, width=FIG_W, height=FIG_H, units="in", res=cfg$render_dpi,
               compression="lzw", background="white")
print(combined); dev.off()

ragg::agg_png(png_path, width=FIG_W, height=FIG_H, units="in", res=cfg$render_dpi, background="white")
print(combined); dev.off()

cat(sprintf(">>> Figure3CD 拼图已存 → PDF:%s | TIFF:%s | PNG:%s\n",
            ifelse(file.exists(pdf_path), "OK", "FAIL"),
            ifelse(file.exists(tiff_path), "OK", "FAIL"),
            ifelse(file.exists(png_path), "OK", "FAIL")))
cat(">>> 框子已对齐等大,字号一致。\n")
