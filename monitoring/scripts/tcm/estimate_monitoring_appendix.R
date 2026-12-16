#!/usr/bin/env Rscript
# Full regressions for the analytical appendix. Keep all intermediate files local.
source("scripts/tcm/rebuild_treatment_states.R",local=TRUE)
reported <- readr::read_tsv(file.path(out,"models.tsv"),show_col_types=FALSE)
workload <- readr::read_tsv(file.path(out,"admin_workload.tsv"),show_col_types=FALSE)
reg <- function(id,X,y,p,scale=100){
  # Use an orthogonal basis per province for identity-working-model CR2.
  fit <- lm.fit(X,y)
  stopifnot(fit$rank==ncol(X))
  blocks <- split(seq_len(nrow(X)),droplevels(factor(p)))
  pieces <- lapply(blocks,function(i){
    if(length(i)<=ncol(X)) return(cbind(X[i,,drop=FALSE],y[i]))
    q <- qr(X[i,,drop=FALSE],LAPACK=TRUE)
    cbind(qr.R(q)[,order(q$pivot),drop=FALSE],qr.qty(q,y[i])[seq_len(ncol(X))])
  })
  z <- do.call(rbind,pieces)
  B <- z[,seq_len(ncol(X)),drop=FALSE]
  Y <- z[,ncol(z)]
  small <- lm(Y~B-1)
  stopifnot(max(abs(coef(small)-fit$coefficients))<1e-6)
  V <- clubSandwich::vcovCR(small,cluster=rep(names(pieces),vapply(pieces,nrow,integer(1))),type="CR2")
  r2 <- 1-sum(fit$residuals^2)/sum((y-mean(y))^2)
  f <- (r2/(ncol(X)-1))/((1-r2)/(nrow(X)-ncol(X)))
  data.frame(model=id,term=colnames(X),beta=scale*fit$coefficients,
    se=scale*sqrt(diag(V)),n=nrow(X),r2=r2,F_ols=f,df1=ncol(X)-1,df2=nrow(X)-ncol(X),row.names=NULL)
}
z <- sets$core8
z$y <- z$tc
f <- update(joint,.~.+mix1+mix2+mix3+mix4+mix5+mix6+mix7)
z <- droplevels(z[complete.cases(z[,all.vars(f)]),])
X <- model.matrix(f,z)
rows <- list()
for(v in c("tc","wm","any_tc","any_minus_share","paired","trend")){
  tr <- v=="trend"
  M <- if(tr) cbind(X,model.matrix(~p,z)[,-1]*(z$year-2011)) else X
  if(tr) colnames(M)[(ncol(X)+1):ncol(M)] <- paste0("trend_",levels(z$p)[-1])
  ans <- reg(v,M,z[[if(tr) "tc" else v]],z$p)
  ref <- if(tr) subset(reported,id=="trend") else subset(reported,id=="joint"&outcome==v)
  pick <- match(c("a","b","workforce"),ans$term)
  ref <- ref[match(c("tcm_bed_SD","general_bed_SD","physician_SD"),ref$term),]
  stopifnot(all(ans$n==22598),max(abs(ans$beta[pick]-ref$pp))<1e-6,
    max(abs(ans$se[pick]*qt(.975,ref$df)+ref$pp-ref$upper))<1e-5)
  rows[[v]] <- ans
}
supply <- readr::read_tsv("results/tcm/province_year_contextual_covariates.tsv",show_col_types=FALSE)
work <- readr::read_tsv("results/tcm/province_year_tcm_physician_workload.tsv",show_col_types=FALSE)
m <- dplyr::inner_join(supply,work,by=c("province","year"))
m$a <- m$value_per_10000_population_tcm_hospital_beds/sa
m$b <- m$value_per_10000_population_comprehensive_hospital_beds/sb
m$workforce <- m$value_per_10000_population_tcm_practicing_assistant_physicians/
   units(d$workforce,d$value_per_10000_population_tcm_practicing_assistant_physicians)
X <- model.matrix(~a+b+workforce+log_gdp_per_capita_current_yuan+urban_population_percent+factor(province)+factor(year),m)
for(v in unique(workload$outcome)){
  ans <- reg(v,X,m[[v]],m$province,1)
  stopifnot(abs(ans$beta[2]-ans$beta[3]-subset(workload,outcome==v & term=="diff")$estimate)<1e-6)
  rows[[v]] <- ans
}
result <- do.call(rbind,rows)
stopifnot(all(is.finite(result$se)))
save_tab(result,"full_regressions")
print(unique(result[c("model","n","r2","F_ols")]))
print(colnames(model.matrix(f,z))[1:27])
print(levels(factor(z$education_group)))
print(levels(factor(z$household_income_quartile)))
