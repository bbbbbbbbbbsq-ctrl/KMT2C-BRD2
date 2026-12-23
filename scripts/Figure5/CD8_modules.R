source("scripts/annotations.R", local=TRUE)

library(Matrix)
sc=readRDS("data/F5/CD8.rds")
m=attr(sc,'meta.data')
rna=attr(sc,'assays')$RNA
x=rna@layers$data
dimnames(x)=list(attr(rna@features,"dimnames")[[1]],attr(rna@cells,"dimnames")[[1]])
stopifnot(identical(colnames(x),rownames(m)))
keep=!is.na(m$patient_group)
m=m[keep,]
x=x[,keep]
stopifnot(identical(colnames(x),rownames(m)))
rm(sc,rna);gc()
out=data.frame(ID=m$orig.ident,sample=m$PatientTypeID,saved=m$patient_group,MMR=m$MMRStatus,subset=m$cd8_subtype)
genes=read.csv("data/F5/genes.csv")
controls=read.csv("data/F5/controls.csv",colClasses="character")
stopifnot(all(c("score","gene") %in% names(controls)),setequal(controls$score,genes$score))
for(i in seq_len(nrow(genes))){
 targets=strsplit(genes$used[i],',')[[1]]
 ctr=unique(controls$gene[controls$score==genes$score[i]])
 stopifnot(length(ctr)==genes$controls[i],all(c(targets,ctr)%in%rownames(x)))
 out[[genes$score[i]]]=colMeans(x[targets,,drop=FALSE])-colMeans(x[ctr,,drop=FALSE])
}
out$Group=out$saved
stopifnot(all(out$saved%in%c('LOF-like dominant','WT-like dominant')))

summarize_panel <- function(records, fields, measures, n, multiplier=1) {
 records$Cells <- 1
 a <- aggregate(records[, c(measures,"Cells")],records[,fields,drop=FALSE],sum)
 a <- a[a$Cells>=n,]
 a[,measures] <- multiplier*a[,measures,drop=FALSE]/a$Cells
 a
}
out$Subset=as.character(out$subset)
out$Q1=as.numeric(out$Cytotoxicity>0 & out$Exhaustion>0)
out$Q2=as.numeric(out$Cytotoxicity<=0 & out$Exhaustion>0)
out$Q3=as.numeric(out$Cytotoxicity<=0 & out$Exhaustion<=0)
out$Q4=as.numeric(out$Cytotoxicity>0 & out$Exhaustion<=0)
out$HighCyto=out$Q1+out$Q4
keys=c("ID","MMR","Group")
subsets=unique(read.csv("data/F5/5H.csv")$Subset)
H=summarize_panel(out[out$Subset %in% subsets,],c(keys,"Subset"),
                  c("Coinhibitory","IFN_response","Activation","Exhaustion"),cfg$min_subset)
K=summarize_panel(out,keys,c("Q1","Q2","Q3","Q4","HighCyto"),cfg$min_cd8,100)
stopifnot(!anyDuplicated(K$ID), !anyDuplicated(H[c("ID","Subset")]))

for(name in c("H","K")){
 src=get(name)
 ref=read.csv(paste0("data/F5/5",name,".csv"))
 keys=setdiff(names(src),"ID")
 sort_rows=function(d) {
   x=d[,keys,drop=FALSE]
   x[]=lapply(x,function(v) if(is.factor(v)) as.character(v) else v)
   x=x[do.call(order, x),,drop=FALSE]
   rownames(x)=NULL
   x
 }
 stopifnot(isTRUE(all.equal(sort_rows(src),sort_rows(ref),tolerance=1e-8)))
 message(name," verified")
}
