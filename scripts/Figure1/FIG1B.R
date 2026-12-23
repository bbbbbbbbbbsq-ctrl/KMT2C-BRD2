source("scripts/annotations.R", local=TRUE)

library(maftools)
library(data.table)
in_dir  <- "data/F1/maf"
out_dir <- "results/F1"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
gene_interest <- "KMT2C"
FONT_SIZE      <- 1.6
SIG_SYM_SIZE   <- 2.5
N_SHIFT_SYM    <- 5
PLOT_SIZE_MM   <- 220
OMA_BOTTOM     <- 2.5
OMA_LEFT       <- 5
OMA_TOP        <- 5
OMA_RIGHT      <- 2
my_somaticInteractions <- maftools::somaticInteractions
hack_env <- new.env(parent = environment(maftools::somaticInteractions))
hack_env$text  <- function(...) { a <- list(...); a$font <- 2; do.call(graphics::text, a) }
hack_env$mtext <- function(...) { a <- list(...); a$font <- 2; do.call(graphics::mtext, a) }
environment(my_somaticInteractions) <- hack_env
run_somatic_interaction <- function(maf_path, cancer_code) {

  cat(sprintf("\n>>> 正在处理: %s\n", cancer_code))
  maf <- read.maf(maf = maf_path, verbose = FALSE)

  gene_summary <- getGeneSummary(maf)$Hugo_Symbol
  top_genes <- unique(c(gene_interest, head(gene_summary,cfg$interaction_neighbors)))

  pdf_path  <- file.path(out_dir, paste0("Figure1B_Interaction_", cancer_code, ".pdf"))
  png_path  <- file.path(out_dir, paste0("Figure1B_Interaction_", cancer_code, ".png"))
  tiff_path <- file.path(out_dir, paste0("Figure1B_Interaction_", cancer_code, ".tiff"))

  plot_size_in <- PLOT_SIZE_MM / 25.4

  draw <- function() {
    par(family = "Arial",
        font = 2, font.main = 2, font.sub = 2,
        ann = FALSE,
        oma = c(OMA_BOTTOM, OMA_LEFT, OMA_TOP, OMA_RIGHT),
        mar = c(2, 2, 2, 2),
        xpd = NA)

    my_somaticInteractions(
      maf = maf, genes = top_genes,
      pvalue = c(0.05, 0.1),
      fontSize = FONT_SIZE,
      sigSymbolsSize = SIG_SYM_SIZE,
      nShiftSymbols = N_SHIFT_SYM
    )
  }

  cairo_pdf(pdf_path, width = plot_size_in, height = plot_size_in,
            family = "Arial", bg = "white")
  draw()
  dev.off()

  png(png_path, width = plot_size_in, height = plot_size_in,
      units = "in", res=cfg$render_dpi, family = "Arial", bg = "white")
  draw()
  dev.off()

  tiff(tiff_path, width = plot_size_in, height = plot_size_in,
       units = "in", res = cfg$render_dpi, compression = "lzw",
       family = "Arial", bg = "white")
  draw()
  dev.off()

  cat(sprintf("✓ %s 完成。\n", cancer_code))
}
configs <- list(
  list(path = "UCEC.txt", code = "UCEC"),
  list(path = "CRC.txt",  code = "CRC")
)
for (conf in configs) {
  fp <- file.path(in_dir, conf$path)
  if (file.exists(fp)) run_somatic_interaction(fp, conf$code)
  else warning("找不到文件: ", fp)
}
