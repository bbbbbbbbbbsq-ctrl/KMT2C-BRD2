cfg <- local({
 tab <- read.csv("settings.csv")
 stopifnot(!anyDuplicated(tab$key),all(is.finite(tab$value)))
 as.list(setNames(tab$value,tab$key))
})

study_values <- function(module_name, set_name) {
  tab <- read.csv("data/annotations/selection.csv", colClasses="character",fileEncoding="UTF-8")
  x <- tab$value[tab$module==module_name & tab$set==set_name]
  if (!length(x) || anyNA(x)) stop("Missing annotation for ",module_name," / ",set_name)
  x
}
