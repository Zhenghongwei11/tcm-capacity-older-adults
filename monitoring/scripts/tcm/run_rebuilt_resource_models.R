#!/usr/bin/env Rscript
source("scripts/tcm/rebuild_treatment_states.R",local=TRUE)
# Quantities are percentage points. Preserve the original scales across deletions.
sc <- units(d$workforce,d$value_per_10000_population_tcm_practicing_assistant_physicians)
save_tab(data.frame(tcm_beds=sa,comprehensive_beds=sb,tcm_physicians=sc),"sd_per_10000")
fit_one <- function(id,z=sets$core8,outcome="tc",k=8,model=joint,trend=FALSE,weight=FALSE,dxmix=FALSE){
  z$y <- z[[outcome]]
  if(weight) z <- subset(z,is.finite(w)&w>0)
  mix <- paste0(if(dxmix) "dmix" else "mix",seq_len(k-1))
  f <- update(model,paste(".~.+",paste(mix,collapse="+")))
  z <- z[complete.cases(z[,all.vars(f)]),]
  z <- droplevels(z)
  X <- model.matrix(f,z)
  if(trend) X <- cbind(X,model.matrix(~p,z)[,-1]*(z$year-2011))
  y <- z$y
  labels <- c("tcm_bed_SD","general_bed_SD","physician_SD","bed_diff_SD","bed_diff_unit","tcm_vs_physician_SD")
  L <- matrix(0,6,ncol(X),dimnames=list(labels,colnames(X)))
  L[1,"a"] <- 1
  if("b" %in% colnames(X)){
    L[2,"b"] <- L[3,"workforce"] <- 1
    L[4,] <- L[1,]-L[2,]
    L[5,] <- L[1,]/sa-L[2,]/sb
    L[6,] <- L[1,]-L[3,]
  } else L <- L[1,,drop=FALSE]
  if(weight){
    est <- drop(L %*% lm.wfit(X,y,z$w)$coefficients)
    lo <- hi <- df <- pv <- NA_real_
  } else {
    # Orthonormal compression inside each province. Small provinces retain every row.
    blocks <- split(seq_len(nrow(X)),z$p)
    compressed <- lapply(blocks,function(i){
      if(length(i)<=ncol(X)) return(cbind(X[i,,drop=FALSE],y[i]))
      q <- qr(X[i,,drop=FALSE],LAPACK=TRUE)
      cbind(qr.R(q)[,order(q$pivot),drop=FALSE],qr.qty(q,y[i])[seq_len(ncol(X))])
    })
    Z <- do.call(rbind,compressed)
    B <- Z[,seq_len(ncol(X)),drop=FALSE]
    Y <- Z[,ncol(Z)]
    fit <- lm(Y~B-1)
    stopifnot(max(abs(coef(fit)-lm.fit(X,y)$coefficients))<1e-6)
    colnames(L) <- names(coef(fit))
    test <- linear_contrast(fit,vcov="CR2",cluster=rep(names(blocks),vapply(compressed,nrow,integer(1))),
                            contrasts=L,p_values=TRUE)
    est <- drop(L %*% coef(fit))
    lo <- test$CI_L; hi <- test$CI_U; df <- test$df; pv <- test$p_val
  }
  data.frame(id,outcome,term=rownames(L),n=nrow(z),people=length(unique(z$person_id)),provinces=nlevels(z$p),
    mean_pct=100*weighted.mean(y,if(weight) z$w else rep(1,nrow(z))),
    pp=est*100,lower=lo*100,upper=hi*100,df,p=pv,row.names=NULL)
}
z <- sets$core8
z$old_any <- z$y
mods <- lapply(c("tc","wm","paired","any_tc","any_minus_share","both","tc_only","wm_only","other","none","old_any"),
               function(v) fit_one("joint",z,v))
mods <- c(mods,list(fit_one("single",model=base),fit_one("plus_age65",model=update(joint,.~.+older)),
  fit_one("trend",trend=TRUE),fit_one("weighted",weight=TRUE),
  fit_one("weight_eligible",subset(z,is.finite(w)&w>0)),
  fit_one("one_valid",subset(z,n_valid==1)),fit_one("multiple_valid",subset(z,n_valid>1)),
  fit_one("all_answered",subset(z,n_unresolved==0 & n_unknown==0)),
  fit_one("old_count",transform(z,chronic_count=original_count)),
  fit_one("allow_unknown",sets$relaxed8),fit_one("harm8",sets$harm8),
  fit_one("extended12",sets$extended12,k=12),fit_one("extended12_acu",sets$extended12,"tc_or_acu",12),
  fit_one("harm12",sets$harm12,k=12)))
for(v in c("missing_share","lo","hi")) mods <- c(mods,list(fit_one("unresolved_scenarios",z,v,dxmix=TRUE)))
res <- do.call(rbind,mods)
check <- subset(res,id=="joint")
get <- function(v) check$pp[check$outcome==v]
stopifnot(length(unique(check$n))==1,all(is.finite(res$pp)),all(res$provinces==28),
  max(abs(get("paired")-get("tc")+get("wm")))<1e-6,
  max(abs(get("any_minus_share")-get("any_tc")+get("tc")))<1e-6,
  max(abs(get("both")+get("tc_only")+get("wm_only")+get("other")+get("none")))<1e-6)
save_tab(res,"models")
omit <- c(lapply(levels(z$p),function(v) fit_one(paste0("omit_",v),z[z$p!=v,])),
  lapply(unique(z$year),function(v) fit_one(paste0("omit_",v),z[z$year!=v,])))
influence <- do.call(rbind,omit)
stopifnot(nrow(influence)==192,all(is.finite(influence$lower)))
save_tab(influence,"influence")
writeLines(capture.output(sessionInfo()),file.path(out,"R_session.txt"))
