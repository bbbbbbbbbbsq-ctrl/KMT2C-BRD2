source("scripts/annotations.R", local=TRUE)

path <- "data/F8/IC50.csv"
out_dir <- "results/F8"
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
meta <- unique(read.csv("data/F9/cells.csv")[c("Cell","Group")])
stopifnot(!anyNA(meta),!anyDuplicated(meta$Cell),all(meta$Group %in% c("WT","LOF")))
status_map <- setNames(meta$Group,meta$Cell)
ord <- c("HT-29", "SW480", "HCT116", "RL95-2", "LS411N")
stopifnot(setequal(names(status_map), ord))
if(!file.exists(path)) stop("找不到输入文件 ",path)
raw <- read.csv(path,check.names=FALSE)
dose <- as.numeric(names(raw)[-1])
stopifnot(names(raw)[1]=="Cell",length(dose)>=4,all(is.finite(dose)),!anyDuplicated(dose),all(dose>=0),any(dose==0))
max_dose <- max(dose)
line <- raw$Cell
stopifnot(setequal(line,ord))

fit_line <- function(ln){
  y <- as.matrix(raw[which(line==ln),-1,drop=FALSE])
  storage.mode(y) <- "double"
  if(nrow(y)<2 || any(!is.finite(y))) stop(ln," 复孔不足或 OD 缺失")
  avg <- colMeans(y)
  sdv <- apply(y,2,sd)
  low <- avg[dose==max_dose]
  ctl <- avg[dose==0]
  if(ctl<=0||ctl<=low) stop(ln," 对照均值不高于 最高浓度 均值或非正，不能可靠拟合下降型曲线。")
  if(low>min(avg) && !isTRUE(all.equal(low,min(avg)))) warning(ln," 最高浓度 不是实测最低均值，仍按原方案锚定。")

  shape <- function(d,par) plogis(exp(par[1])*(par[2]-log(d)))
  amp <- function(w) sum((avg-low)*w)/sum(w*w)
  loss <- function(par){
    w <- shape(dose,par)
    sum(((avg-low-amp(w)*w)/(ctl-low))^2)
  }
  interior <- dose>0 & avg>low & avg<ctl
  if(sum(interior)<2) stop(ln," Insufficient interior observations for initialization")
  d <- dose[interior]
  logodds <- qlogis((avg[interior]-low)/(ctl-low))
  slopes <- -diff(logodds[order(d)])/diff(sort(log(d)))
  slopes <- slopes[is.finite(slopes) & slopes>0]
  if(!length(slopes)) stop(ln," No observed descending slope")
  starts <- expand.grid(b=unique(pmin(cfg$slope_upper,pmax(cfg$slope_lower,slopes))),e=dose[dose>0])
  fits <- lapply(seq_len(nrow(starts)),function(i)
    optim(log(unlist(starts[i,])),loss,method="L-BFGS-B",lower=log(c(cfg$slope_lower,cfg$ed_lower)),upper=log(c(cfg$slope_upper,cfg$ed_upper)),
          control=list(factr=cfg$optimizer_factr)))
  ok <- vapply(fits,function(f) f$convergence==0,logical(1))
  if(!any(ok)) stop(ln," 拟合未收敛")
  best <- fits[ok][[which.min(vapply(fits[ok],function(f) f$value,numeric(1)))]]
  par <- best$par
  b <- exp(par[1]); ed <- exp(par[2])
  upper <- low+amp(shape(dose,par))
  if(upper<=0||upper<=low) stop(ln," 上平台异常")
  flag <- if(isTRUE(all.equal(b,cfg$slope_upper))||isTRUE(all.equal(b,cfg$slope_lower))||ed<min(dose[dose>0])||ed>=max_dose) "Check fit / dose coverage" else "OK"
  if(flag!="OK") warning(ln," 斜率接近边界或 ED50 不在非零实测浓度范围内，需核查。")
  list(tab=data.frame(line=ln,status=status_map[[ln]],relative_IC50_uM=ed,lower_OD=low,upper_OD=upper,
                      slope=b,midpoint_pct=50*(1+low/upper),n=nrow(y),fit_check=flag),
       obs=data.frame(line=ln,conc_uM=dose,mean_OD=avg,sd_OD=sdv,viability_pct=100*avg/upper,sd_pct=100*sdv/upper))
}
fits <- setNames(lapply(ord,fit_line),ord)
tab <- do.call(rbind,lapply(fits,"[[","tab"))
obs <- do.call(rbind,lapply(fits,"[[","obs"))
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
out <- file.path(out_dir,"IC50_KMT2C_WTvsLOF_SW480")
write.csv(tab,paste0(out,"_IC50.csv"),row.names=FALSE)
write.csv(obs,paste0(out,"_observed.csv"),row.names=FALSE)
print(tab,digits=5)
message("输出目录 ",out_dir)
