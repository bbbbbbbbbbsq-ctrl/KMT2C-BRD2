source("scripts/annotations.R", local=TRUE)

library(dplyr); library(readxl)

QVAL_CUT <- cfg$figure7_volcano_qval_cut
LFC_CUT <- cfg$figure7_volcano_lfc_cut

in_fp   <- "data/F7/RNA.xlsx"
out_dir <- "results/F7"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

df <- as.data.frame(read_excel(in_fp))
stopifnot(all(c("gene_id", "gene_name", "log2(fc)", "qval") %in% names(df)),
          !anyNA(df$gene_id), !anyDuplicated(df$gene_id))
dat <- df %>%
  transmute(id = gene_id, gene = gene_name, log2FC = as.numeric(.data[["log2(fc)"]]), qval = as.numeric(qval))
stopifnot(all(is.finite(dat$log2FC)), all(is.finite(dat$qval)), all(between(dat$qval, 0, 1)))
dat <- dat %>%
  mutate(sig = case_when(qval < QVAL_CUT & log2FC >  LFC_CUT ~ "Up",
                         qval < QVAL_CUT & log2FC < -LFC_CUT ~ "Down",
                         TRUE ~ "NS"))

if ("significant" %in% names(df) && !all((dat$sig != "NS") == (tolower(df$significant) == "yes")))
  warning("The thresholds give different calls from the source workbook.")
write.csv(as.data.frame(table(dat$sig)), file.path(out_dir, "7H_counts.csv"), row.names = FALSE)
