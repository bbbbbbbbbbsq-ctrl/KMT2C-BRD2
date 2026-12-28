source("scripts/annotations.R", local=TRUE)

library(clusterProfiler)
library(dplyr)
library(readxl)

t_fp <- "data/F7/t.csv"

in_fp    <- "data/F7/RNA.xlsx"
out_dir  <- "results/F7"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

exclude_pathways <- study_values("Figure7/hallmark.R", "exclude_pathways")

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
  message("Using the supplied enrichment summary. No GSEA refit.")
  tab <- read.csv("data/F7/Hallmark.csv", stringsAsFactors = FALSE)
}

res_df <- tab %>%
  mutate(Description   = gsub("_"," ", gsub("^HALLMARK_","", ID)),
         GeneRatio_num = setSize/max(setSize),
         signif = case_when(p.adjust<0.001~"***", p.adjust<0.01~"**",
                            p.adjust<0.05~"*", TRUE~"")) %>%
  filter(!(Description %in% exclude_pathways))
cat(sprintf("    剔除无关通路后剩: %d\n", nrow(res_df)))

if (file.exists(t_fp)) {
write.csv(res_df %>% arrange(desc(NES)) %>%
            select(ID, Description, NES, setSize, pvalue, p.adjust, signif),
          file.path(out_dir, "HCT116_siBRD2_Hallmark_GSEA_results.csv"), row.names=FALSE)

write.csv(as.data.frame(res)[, c("ID","setSize","enrichmentScore",
                                 "NES","pvalue","p.adjust","core_enrichment")],
          file = file.path(out_dir, "TableS_Hallmark_GSEA_full.csv"),
          row.names = FALSE)
}
