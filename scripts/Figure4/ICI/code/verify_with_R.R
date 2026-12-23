suppressPackageStartupMessages(library(survival))
a <- grep('^--file=',commandArgs(),value=TRUE)
root <- if(length(a)) dirname(dirname(normalizePath(sub('^--file=','',a[1])))) else getwd()
s <- read.csv(file.path(root,'data','Samstein.csv'),check.names=FALSE)
c <- read.csv(file.path(root,'data','CHORD.csv'),check.names=FALSE)
subd <- function(d,def,cancer) {
 if(cancer=='CRC') d <- d[d[['Cancer.Type']]=='Colorectal Cancer',,drop=FALSE]
 if(def=='pLOF') d <- d[d$Group %in% c('pLOF','WT'),,drop=FALSE]
 d$variant <- as.integer(d$Group!='WT'); d
}
results <- list(); ii <- 0
for(cohort in c('Samstein_verified','CHORD_nonoverlap')) for(def in c('pLOF','MUT')) for(cancer in c('CRC','Pancancer')) {
 d0 <- subd(if(cohort=='Samstein_verified') s else c,def,cancer)
 modes <- if(cohort=='Samstein_verified') {
  if(cancer=='CRC') c('CRC_unadjusted','CRC_logTMB') else c('Unadjusted','Clinical_cancer_stratified','Main_logTMB','Linear_TMB','Panel_adjusted')
 } else c('Unadjusted','logTMB','MSI_complete_case_logTMB')
 for(mode in modes) {
  d <- d0; rhs <- 'variant'
  if(cohort=='Samstein_verified') {
   if(mode=='CRC_logTMB') rhs <- paste(rhs,'+ log2(TMB+1)')
   if(!mode %in% c('Unadjusted','CRC_unadjusted','CRC_logTMB')) {
    rhs <- paste(rhs,'+ factor(Age_decade) + factor(GENDER) + factor(Drug_class) + strata(Cancer.Type)')
    if(mode %in% c('Main_logTMB','Panel_adjusted')) rhs <- paste(rhs,'+ log2(TMB+1)')
    if(mode=='Linear_TMB') rhs <- paste(rhs,'+ TMB')
    if(mode=='Panel_adjusted') rhs <- paste(rhs,'+ factor(Gene.Panel)')
   }
  } else if(mode!='Unadjusted') {
   if(mode=='MSI_complete_case_logTMB') d <- d[d$MSI_group %in% c('MSS','MSI'),,drop=FALSE]
   rhs <- paste(rhs,'+ log2(TMB+1)')
   if(cancer=='Pancancer') {d <- d[d$GENDER %in% c('Female','Male'),,drop=FALSE];rhs <- paste(rhs,'+ factor(GENDER) + factor(Drug_class) + strata(Cancer.Type)')}
   if(mode=='MSI_complete_case_logTMB') rhs <- paste(rhs,'+ factor(MSI_group)')
  }
  fm <- as.formula(paste('Surv(SURVIVAL_MONTHS,SURVIVAL_EVENT) ~',rhs));fit <- coxph(fm,data=d,ties='efron');z <- summary(fit)
  ii<-ii+1;results[[ii]]<-data.frame(cohort=cohort,cancer=cancer,definition=def,model=mode,n=nrow(d),HR_R=z$conf.int['variant','exp(coef)'],P_R=z$coefficients['variant','Pr(>|z|)'])
 }
}
r <- do.call(rbind,results)
sr <- read.csv(file.path(root,'statistics','Samstein_model_results.csv'));cr <- read.csv(file.path(root,'statistics','CHORD_model_results.csv'))
p <- rbind(sr[,c('cohort','cancer','definition','model','HR','P')],cr[,c('cohort','cancer','definition','model','HR','P')])
z <- merge(r,p,by=c('cohort','cancer','definition','model'));z$HR_difference <- z$HR_R-z$HR;z$P_difference<-z$P_R-z$P
write.csv(z,file.path(root,'statistics','R_independent_verification.csv'),row.names=FALSE)
if(any(abs(z$HR_difference)>1e-4 | abs(z$P_difference)>1e-5)) stop('Differences exceed numerical tolerance: inspect R_independent_verification.csv')
cat('Verified',nrow(z),'Cox models against R survival.\n')
