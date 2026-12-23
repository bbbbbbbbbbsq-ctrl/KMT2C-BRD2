check_states <- function(bulk, epithelial, archived = NULL) {
  ids <- read.csv("data/F5/reference.csv")$ID
  stopifnot(length(ids)>0L, !anyDuplicated(ids), all(ids %in% colnames(bulk)),
            !anyDuplicated(rownames(bulk)), !anyDuplicated(rownames(epithelial)),
            !anyDuplicated(colnames(epithelial)), ncol(epithelial)>0L)
  genes <- intersect(rownames(bulk), rownames(epithelial))
  stopifnot(length(genes)>1)
  z <- cbind(as.matrix(bulk[genes,ids,drop=FALSE]),
             as.matrix(epithelial[genes,,drop=FALSE]))
  z <- limma::normalizeQuantiles(z)
  i <- seq_along(ids)
  avg <- colMeans(cor(z[,i,drop=FALSE],z[,-i,drop=FALSE]))
  bounds <- quantile(avg, c(.25,.75))
  state <- ifelse(avg<=bounds[1],"WT-like",
                  ifelse(avg>=bounds[2],"LOF-like","Background"))
  names(state) <- colnames(epithelial)
  print(table(state))
  if (!is.null(archived)) {
    stopifnot(all(names(state) %in% names(archived)))
    print(table(projected=state, archived=archived[names(state)]))
  }
  invisible(data.frame(mean_correlation=avg, state=state))
}
