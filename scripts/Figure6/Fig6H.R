source("scripts/annotations.R", local=TRUE)
library(ggplot2)
library(patchwork)
dir.create("results",showWarnings=FALSE)
out <- function(x,f)write.csv(x,file.path("results",paste0(f,".csv")),row.names=FALSE,na="")

drugs <- study_values("Figure6/Fig6H.R", "drugs")
read0 <- function(path) read.csv(path,check.names=FALSE,fileEncoding="UTF-8-BOM")
get_models <- function(){
 a <- read0("data/F6/6H.csv")
 m <- read0("data/F6/CRC.csv")
 stopifnot(!anyDuplicated(m$ID), all(a$Group==m$Group[match(a$ID,m$ID)]))
 stopifnot(setequal(unique(a$Drug),drugs))
 a
}
calculate <- function(a){
 stopifnot(all(a$Group %in% c("WT","LOF","MUT")), !anyDuplicated(a[c("ID","Drug")]))
 stopifnot(all(as.logical(a$include)==(a$Group %in% c("WT","LOF"))))
 a$include <- as.logical(a$include)
out(a,"Fig6H_models")
s <- do.call(rbind,lapply(drugs,function(z){
 g <- a[a$Drug==z,]
 x <- g$lnIC50[g$Group=="LOF"]
 y <- g$lnIC50[g$Group=="WT"]
 stopifnot(!anyDuplicated(c(x,y)))
 tst <- wilcox.test(x,y,alternative="two.sided",exact=TRUE)
 data.frame(drug=z,n_WT=length(y),n_LOF=length(x),excluded=sum(!g$include),
  median_WT=median(y),median_LOF=median(x),Cliff_delta=2*as.numeric(tst$statistic)/(length(x)*length(y))-1,P=tst$p.value)
}))
s$BH_5 <- p.adjust(s$P,method="BH")

 s$label <- as.character(cut(s$P,c(-Inf,.0001,.001,.01,.05,.10,Inf),
                        labels=c("****","***","**","*","\u2020","ns"),right=FALSE))
 write.csv(s,"results/Fig6H_stats.csv",fileEncoding="UTF-8",row.names=FALSE)
 s
}

plot6H <- function(a,s){
 panels <- lapply(drugs,function(drug){
   g <- a[a$Drug==drug & a$Group %in% c("WT","LOF"),]
   g$Group <- factor(g$Group,levels=c("WT","LOF"))
   score <- g$lnIC50
   stopifnot(all(is.finite(score)),all(table(g$Group)>1))
   pad <- diff(range(score))/10
   top <- max(score)+pad
   label <- s$label[match(drug,s$drug)]
   ggplot(g,aes(Group,lnIC50,fill=Group))+
     geom_violin(alpha=.35,colour=NA)+
     geom_point(aes(colour=Group),size=.6,alpha=.6)+
     geom_boxplot(width=.4,fill=NA,outlier.shape=NA)+
     scale_fill_manual(values=c(WT="#5B8FA8",LOF="#C26B51"),aesthetics=c("colour","fill"))+
     annotate("segment",x=1,xend=2,y=top,yend=top)+
     annotate("text",x=mean(seq_along(levels(g$Group))),y=top+pad,label=label,fontface="bold")+
     facet_wrap(~Drug)+labs(x=NULL,y=expression(ln(IC[50])))+
     theme_classic(base_family="Arial")+
     theme(legend.position="none",strip.background=element_rect(fill="white"),
           strip.text=element_text(face="bold"),axis.text=element_text(colour="black",face="bold"))
 })
 columns <- ceiling(sqrt(length(panels)))
 rows <- split(seq_along(panels),ceiling(seq_along(panels)/columns))
 bands <- lapply(rows,function(ids){
   gap <- (columns-length(ids))/2
   band <- wrap_plots(panels[ids],nrow=1)
   if(!gap) return(band)
   wrap_plots(plot_spacer(),band,plot_spacer(),nrow=1,widths=c(gap,length(ids),gap))
 })
 print(wrap_plots(bands,ncol=1))
}
run <- function(){
 stopifnot(capabilities("cairo"))
 a <- get_models()
 s <- calculate(a)
 print(s)
 cairo_pdf("results/Fig6H.pdf",width=11,height=7,family="Arial",fallback_resolution=cfg$render_dpi)
 plot6H(a,s);dev.off()
 png("results/Fig6H.png",width=11,height=7,units="in",res=cfg$render_dpi,type="cairo",bg="white")
 plot6H(a,s);dev.off()
 tiff("results/Fig6H.tiff",width=11,height=7,units="in",res=cfg$render_dpi,type="cairo",bg="white",compression="lzw")
 plot6H(a,s);dev.off()
 capture.output(sessionInfo(),file="results/R_session.txt")
}
run()
