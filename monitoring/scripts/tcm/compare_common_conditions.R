#!/usr/bin/env Rscript
# Analytical extension to version 1.1.0, run from its monitoring directory
# after bash run.sh. All outputs are local aggregates. No new data inputs.
suppressPackageStartupMessages(library(dplyr))
stopifnot(file.exists("scripts/tcm/resource_inputs.R"),
          file.exists("results/monitoring/decomposition.tsv"))
source("scripts/tcm/rebuild_treatment_states.R",local=TRUE)
dest <- file.path(out,"comparison")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
write_review <- function(x,n) readr::write_tsv(x,file.path(dest,paste0(n,".tsv")))
a <- sets$core8
z <- subset(a,n_valid>0)
stopifnot(!anyDuplicated(z[c('person_id','year')]),nrow(z)==24887L)
r <- function(k) readr::read_tsv(file.path(out,paste0(k,'.tsv')),show_col_types=FALSE)
waves <- a |> group_by(year) |> summarise(N=n(),Q=sum(n_valid>0),K=sum(n_valid),D=sum(n_dx),
  uptake=sum(any_tc,na.rm=TRUE),T=round(sum(n_valid*tc,na.rm=TRUE)),
  any=uptake/Q,share=mean(tc,na.rm=TRUE),pooled=T/K,all_positive=uptake/N,
  eligible=Q/N,valid_per_link=K/N,dx_per_link=D/N,valid_per_eligible=K/Q)
stopifnot(all(waves$K==subset(r('flow'),set=='core8')$valid_items),sum(waves$T)==9617)
write_review(waves,"waves")
cells <- z |> group_by(year,k=pmin(n_valid,4)) |>
  summarise(n=n(),any=mean(any_tc),share=mean(tc),.groups="drop") |>
  group_by(year) |> mutate(w=n/sum(n)) |> ungroup()
write_review(cells,"cells")
decomp_pair <- function(u,v,s) {
  x <- filter(cells,year==u); y <- filter(cells,year==v)
  stopifnot(all(x$k==y$k))
  within <- sum((x$w+y$w)/2*(y[[s]]-x[[s]]))
  mix <- sum((y$w-x$w)*(x[[s]]+y[[s]])/2)
  data.frame(start=u,end=v,outcome=s,mix_pp=100*mix,within_pp=100*within,total_pp=100*(within+mix))
}
periods <- bind_rows(lapply(c('any','share'),function(s)
  bind_rows(lapply(combn(waves$year,2,simplify=FALSE),function(pair) decomp_pair(pair[1],pair[2],s)))))
write_review(periods,"periods")
ep <- subset(periods,start==2011&end==2018)
for(i in 1:2)stopifnot(max(abs(unlist(ep[i,c("total_pp","mix_pp","within_pp")])-r("decomposition")$estimate[3*i-2:0]))<1e-8)
x <- subset(z,year==2011); y <- subset(z,year==2018)
j <- match(x$person_id,y$person_id)
b <- x[!is.na(j),]; e <- y[j[!is.na(j)],]
stopifnot(nrow(b)==2896,all(b$person_id==e$person_id))
mixnames <- paste0('mix',1:8)
same <- rowSums(abs(b[,mixnames]-e[,mixnames]))==0
paired <- function(idx,group) data.frame(group,n=sum(idx),first=mean(b$n_valid[idx]),last=mean(e$n_valid[idx]),
   any_pp=100*mean((e$any_tc-b$any_tc)[idx]),share_pp=100*mean((e$tc-b$tc)[idx]),
   gap_pp=100*mean((e$any_minus_share-b$any_minus_share)[idx]))
pan <- bind_rows(paired(rep(TRUE,nrow(b)),"all"),paired(b$n_valid==e$n_valid,"same_K"),
  paired(b$n_valid<e$n_valid,"K_up"),paired(b$n_valid>e$n_valid,"K_down"),paired(same,"identical_conditions"))
write_review(pan,'panel')
# Endpoint overlap within the linked age-eligible frame, not survival or attrition.
ids18 <- a$person_id[a$year==2018]
write_review(data.frame(people=n_distinct(z$person_id),base=nrow(x),both_eligible=nrow(b),
  linked_but_ineligible=sum(x$person_id%in%ids18)-nrow(b),outside_linked_frame=sum(!x$person_id%in%ids18)),'coverage')
# How much of the 2018 valid roster used the preload? This does not identify a causal effect.
h4 <- subset(a,year==2018)
id4 <- match(h4$ID,h$ID)
stopifnot(!anyNA(id4))
valid <- as.matrix(h4[,mixnames])>0; valid[is.na(valid)] <- FALSE
prior <- sapply(codes[1:8],function(k)h[[paste0('zdisease_',k,'_')]][id4]%in%1)
denial <- sapply(codes[1:8],function(k)h[[paste0('da010_w4_',k,'__s99')]][id4]%in%99)
write_review(data.frame(valid=sum(valid),valid_prior=sum(prior&valid),valid_no_prior=sum(!prior&valid),
  denials=sum(denial),denials_prior=sum(denial&prior),eligible_only_prior=sum(rowSums(valid)>0 & rowSums(valid&!prior)==0)),'preload')
# Separate imperfect adjustment for reported conditions from outcome eligibility.
stopifnot(all(a$year==sets$extended12$year),all(a$person_id==sets$extended12$person_id))
a$partial <- sets$extended12$n_unknown>0
a$y <- a$tc
f <- update(joint,.~.+mix1+mix2+mix3+mix4+mix5+mix6+mix7)
m <- a[complete.cases(a[,all.vars(f)]),]
stopifnot(nrow(m)==22598)
fit <- function(dat,form,label){
 co <- coef(lm(form,dat))
 data.frame(label,n=nrow(dat),partial=sum(dat$partial),mismatch=sum(dat$n_valid!=dat$chronic_count),
   tcm=100*co[['a']],diff=100*(co[['a']]-co[['b']]))
}
mods <- bind_rows(fit(m,f,'original'),fit(m,update(f,.~.-chronic_count),'drop_count'),
  fit(m,update(f,.~.+partial),'add_unknown_indicator'),fit(subset(m,!partial),f,'all_12_dx_known'))
write_review(mods,"counts")
# Endpoints and adjacent waves with the same province bootstrap weights.
# This is an exploratory check, not a reconstruction of the entire sampling design.
set.seed(20261216)
G <- nlevels(z$p)
W <- cbind(rep(1,G),replicate(4999L,tabulate(sample.int(G,G,TRUE),nbins=G)))
by_prov <- function(dat,values) {
 y <- rowsum(as.matrix(values),factor(dat$p,levels=levels(z$p)))
 crossprod(W[match(rownames(y),levels(z$p)),,drop=FALSE],y)
}
stat <- function(dat) {
 cnt <- by_prov(dat,cbind(n=rep(1,nrow(dat)),u=dat$any_tc,s=dat$tc))
 stopifnot(all(cnt[,1]>0))
 out <- cnt[,2:3]/cnt[,1]
 cbind(out,gap=out[,1]-out[,2])
}
summ <- function(mat,tag){
 data.frame(group=tag,measure=colnames(mat),pp=100*mat[1,],
  low=100*apply(mat[-1,],2,quantile,.025),high=100*apply(mat[-1,],2,quantile,.975),row.names=NULL)
}
changes <- function(d,tag,first=2011,last=2018) {
 summ(stat(d[d$year==last,])-stat(d[d$year==first,]),tag)
}
p1 <- stat(y)-stat(x)
check <- r('decomposition')[c(1,4,7),]
main <- summ(p1,'endpoints')
stopifnot(max(abs(main$low-check$lower),abs(main$high-check$upper))<1e-7)
# Weighted bootstrap with positive observed weights only.
wt <- function(q){
 q <- subset(q,is.finite(w)&w>0)
 cnt <- by_prov(q,cbind(n=q$w,u=q$any_tc*q$w,s=q$tc*q$w))
 u <- cnt[,2:3]/cnt[,1]
 cbind(u,gap=u[,1]-u[,2])
}
unc <- bind_rows(main,changes(z,'11-13',2011,2013),changes(z,'13-15',2013,2015),changes(z,'15-18',2015,2018),
  summ(wt(y)-wt(x),'weighted'), changes(subset(sets$harm8,n_valid>0),'harm8'),
  bind_rows(lapply(1:4,function(i) changes(subset(z,pmin(n_valid,4)==i),paste0('Kgroup',i)))))
write_review(unc,'province_intervals')
# Condition response counts are mutually exclusive. Count raw denials separately.
ss <- bind_rows(states) |> filter(method=='route',condition%in%dxs[1:8]) |> group_by(year,status,diagnosis) |> summarise(n=sum(items),.groups='drop')
write_review(ss,'routing')
stopifnot(sum(ss$n)==291288, sum(ss$n[ss$status=='diagnosis_denied'])==1401,
 sum(ss$n[ss$status=='diagnosed_no_answer'])==266, sum(ss$n[ss$status=='option_conflict'])==22)
# A fixed roster within each person: retain only the disease items with
# valid treatment answers at BOTH endpoints. The roster differs across people.
# No imputation for an absent or unanswered item.
common <- (as.matrix(b[,mixnames])>0) & (as.matrix(e[,mixnames])>0)
pick <- rowSums(common)>0
fixed <- function(dat){
  scored <- as.matrix(dat[,paste0("condition_tcm_",dxs[1:8])])
  stopifnot(all(rowSums((as.matrix(dat[,mixnames])>0) & scored)==round(dat$tc*dat$n_valid)))
  dat$tc <- rowSums(common & scored)/rowSums(common)
  dat$any_tc <- as.numeric(dat$tc>0)
  dat[pick,]
}
fixed1 <- fixed(b);fixed2 <- fixed(e)
paircmp <- function(u,v,s){
 delta <- (v$any_tc-u$any_tc)-(v$tc-u$tc)
 data.frame(type=s,n=nrow(u),any_11=mean(u$any_tc),any_18=mean(v$any_tc),
  share_11=mean(u$tc),share_18=mean(v$tc),any_pp=100*mean(v$any_tc-u$any_tc),
  share_pp=100*mean(v$tc-u$tc),gap_pp=100*mean(delta))
}
write_review(bind_rows(paircmp(b[pick,],e[pick,],'original_on_common_sample'),
  paircmp(fixed1,fixed2,'common_only')),'common_roster')
# Check how much of the full-sample recorded-positive change tracks eligibility.
f1 <- waves[1,]; f4 <- waves[4,]
write_review(data.frame(eligibility_pp=50*(f4$eligible-f1$eligible)*(f4$any+f1$any),
  conditional_pp=50*(f4$any-f1$any)*(f4$eligible+f1$eligible),
  total_pp=100*(f4$all_positive-f1$all_positive)),'all_linked')
# Paired province bootstrap for change in the gap under both rosters.
# Cluster both observations by the person's baseline province.
u <- b[pick,]; v <- e[pick,]
diffgap <- function(first,last) (last$any_tc-first$any_tc)-(last$tc-first$tc)
delta1 <- diffgap(u,v); delta2 <- diffgap(fixed1,fixed2)
sums <- by_prov(u,cbind(n=rep(1,nrow(u)),original=delta1,common=delta2,attenuation=delta1-delta2))
write_review(summ(sums[,-1]/sums[,1],'common_persons'),"common_intervals")

# Compare like-for-like: same persons, same items, same treatment measure.
# Keep separate the mechanically identical outcomes when only one item remains.
kc <- rowSums(common)[pick]
stopifnot(all(kc>0),all(u$person_id==v$person_id),all(fixed1$person_id==fixed2$person_id),
          all(abs(delta2[kc==1])<1e-10))
compare_sets <- function(i,label) {
 vals <- cbind(n=1,full_any=v$any_tc-u$any_tc,full_share=v$tc-u$tc,
  common_any=fixed2$any_tc-fixed1$any_tc,common_share=fixed2$tc-fixed1$tc,
  full_gap=delta1,common_gap=delta2,change=delta1-delta2)
 scores <- by_prov(u[i,],vals[i,])
 stopifnot(all(scores[,1]>0))
 tab <- summ(scores[,-1]/scores[,1],label)
 tab$n <- sum(i)
 tab$provinces <- n_distinct(u$p[i])
 tab$common_records <- sum(kc[i])
 tab
}
paired_rows <- bind_rows(compare_sets(kc>0,'all'),compare_sets(kc==1,'one'),
                         compare_sets(kc>=2,'two_plus'))
write_review(paired_rows,'paired_checks')
# Compare both definitions for adjacent surveys. These are point estimates only for
# each pair. The eligible set can change by interval.
adj <- function(yr1,yr2){
 one <- subset(z,year==yr1)
 two <- subset(z,year==yr2)
 ii <- match(one$person_id,two$person_id)
 aa <- one[!is.na(ii),]; bb <- two[ii[!is.na(ii)],]
 stopifnot(all(aa$person_id==bb$person_id))
 both <- as.matrix(aa[mixnames])>0 & as.matrix(bb[mixnames])>0
 k <- rowSums(both)
 use <- function(data){
  yn <- as.matrix(data[paste0('condition_tcm_',dxs[1:8])])
  tot <- rowSums(both & yn)
  cbind(any=as.numeric(tot>0),share=tot/k)
 }
 pair <- use(bb)-use(aa)
 orig <- cbind(any=bb$any_tc-aa$any_tc,share=bb$tc-aa$tc)
 take <- k>0
 data.frame(start=yr1,end=yr2,both=nrow(aa),n=sum(take),mean_k=mean(k[take]),
   any_pp=mean(orig[take,1])*100,share_pp=mean(orig[take,2])*100,
   common_any_pp=mean(pair[take,1])*100,common_share_pp=mean(pair[take,2])*100)
}
write_review(bind_rows(adj(2011,2013),adj(2013,2015),adj(2015,2018),adj(2011,2018)),'adjacent_pairs')
# Count how many valid treatment records correspond to preloaded disease,
# including corrected reports in 2013 and 2015. Paths are not interchangeable.
paths <- lapply(1:4,function(wave){
 z0 <- a[a$wave==wave,]
 fp <- list.files(Sys.glob(sprintf("data/raw/charls/downloads/wave%d_*/all_modules",wave)),
     "^health_status_and_functioning[.]dta$",full.names=TRUE,ignore.case=TRUE)
 raw <- haven::read_dta(fp,col_select=tidyselect::matches("^da0(07|08|10)|^z(da00[78]|disease)|^ID$"))
 ix <- match(z0$ID,raw$ID)
 stopifnot(!anyNA(ix),!anyDuplicated(raw$ID))
 valid <- as.matrix(z0[mixnames])>0
 valid[is.na(valid)] <- FALSE
 flags <- function(prefix,code=1) sapply(codes[1:8],function(k){
   col <- paste0(prefix,k,"_")
   stopifnot(col%in%names(raw))
   raw[[col]][ix]%in%code
 })
 current <- flags("da007_")
 current[,2] <- current[,2] | raw$da008_5_[ix]%in%1
 prev <- corrected <- later <- matrix(FALSE,nrow(valid),8)
 if(wave%in%2:3){
   prior <- flags("zda007_")
   prior[,2] <- prior[,2] | raw$zda008_5_[ix]%in%1
   prev <- prior & flags("da007_w2_1_")
   corrected <- !prior & flags("da007_w2_1_",2)
   later <- flags("da007_w2_2_")
 }
 if(wave==4)prev <- flags("zdisease_")
 stopifnot(all(!valid | current | prev | corrected | later))
 # Test reliance on inferring corrected disease histories from disagreement
 # with a nonpositive preloaded record, with no other current positive flag.
 ambiguous <- corrected & !later & !current
 retain <- valid & !ambiguous
 affirmative <- as.matrix(z0[paste0('condition_tcm_',dxs[1:8])])
 nt <- rowSums(retain & affirmative)
 nk <- rowSums(retain)
 uncertain_lung <- if(wave==4) sum(valid[,2]&prev[,2]&raw$da008_5_[ix]%in%3) else NA_integer_
 # Mutually exclusive reporting priority for overlap in source flags.
 data.frame(year=unique(z0$year),valid=sum(valid),prior=sum(valid & prev),
   corrected=sum(valid & !prev & corrected),interval_dx=sum(valid & !prev & !corrected & later),
   direct_or_self=sum(valid & !prev & !corrected & !later & current),
   overlap_flags=sum(valid & (prev+corrected+later+current>1)),
   correction_only=sum(ambiguous & valid),alt_n=sum(nk>0),
   alt_any=mean(nt[nk>0]>0),alt_share=mean((nt/nk)[nk>0]),uncertain_lung)
})
write_review(bind_rows(paths),'paths')

# Restricted wild cluster bootstrap-t for the bed comparisons in this
# exploratory extension. QR score implementation, checked against direct refits.
wild <- function(yy,label,contrast='diff',B=9999L){
 X <- model.matrix(f,m)
 if(contrast=='diff') X[,'b'] <- X[,'a']+X[,'b']
 # beta_a in the reparameterized model equals the original bed slope difference.
 k <- which(colnames(X)=='a')
 Q <- qr.Q(qr(X)); g <- as.integer(droplevels(m$p)); ng <- max(g)
 res0 <- lm.fit(X[,-k],yy)$residuals
 fit <- lm.fit(X,yy)
 unit <- lm.fit(X[,-k],X[,k])$residuals
 l <- unit/sum(unit^2)
 cor1 <- ng/(ng-1)*(nrow(X)-1)/(nrow(X)-ncol(X))
 t_direct <- function(fit) fit$coefficients[k]/sqrt(cor1*sum(rowsum(l*fit$residuals,g)^2))
 t0 <- t_direct(fit)
 set.seed(20261216)
 Wb <- matrix(sample(c(-sqrt(1.5),-1,-sqrt(.5),sqrt(.5),1,sqrt(1.5)),ng*B,TRUE),ng)
 sc <- rowsum(l*res0,g)
 scores <- drop(sc)*Wb - (rowsum(Q*l,g)%*%t(rowsum(Q*res0,g)))%*%Wb
 ts <- drop(crossprod(sc,Wb))/sqrt(cor1*colSums(scores^2))
 for(i in 1:3) {
  fitb <- lm.fit(X,yy-res0+res0*Wb[g,i])
  stopifnot(abs(t_direct(fitb)-ts[i])<1e-6)
 }
 stopifnot(all(is.finite(ts)))
 data.frame(outcome=label,contrast,pp=100*unname(fit$coefficients[k]),B,
  p=(1+sum(abs(ts)>=abs(t0)))/(1+B))
}
wb <- bind_rows(wild(m$tc,'tc','tcm'),wild(m$tc,'tc'),wild(m$any_tc,'any_tc'),
                wild(m$any_minus_share,'any_minus_share'))
for(i in seq_len(nrow(wb))){
 term0 <- if(wb$contrast[i]=='diff') 'bed_diff_SD' else 'tcm_bed_SD'
 expected <- r('models') |> filter(id=='joint',term==term0,outcome==wb$outcome[i])
 stopifnot(nrow(expected)==1, abs(expected$pp-wb$pp[i])<1e-6)
}
write_review(wb,'wild')
# Reference calculation: preserve each person's number of common conditions,
# average over every subset of that size from the wave's own answers.
# This changes the probability of any use but preserves the expected share.
pany <- function(d,k) {
  n <- d$n_valid
  used <- round(d$tc*n)
  stopifnot(all(k>=1 & k<=n))
  expected <- 1-choose(n-used,k)/choose(n,k)
  # Verify the formula for every observed combination by enumerating sets.
  cells <- unique(data.frame(n,used,k,expected))
  for(i in seq_len(nrow(cells))) {
    g <- cells[i,]
    val <- mean(combn(seq_len(g$n),g$k,FUN=function(ix) any(ix<=g$used)))
    stopifnot(abs(val-g$expected)<1e-10)
  }
  expected
}
count_change <- pany(v,kc)-pany(u,kc)
gap_count <- count_change-(v$tc-u$tc)
matched_count <- function(idx,tag) {
  h <- cbind(n=1,any=count_change,share=v$tc-u$tc,gap=gap_count,
             number=delta1-gap_count,identity=gap_count-delta2)
  agg <- by_prov(u[idx,],h[idx,])
  summ(agg[,-1]/agg[,1],tag)
}
write_review(bind_rows(matched_count(kc>0,'all'),matched_count(kc>=2,'two_plus')),'equal_number')

# Full parameter estimates and CR2 standard errors for exploratory count checks.
# Compress the design within province using QR; validate against ordinary OLS.
sensitivity <- function(data,formula,tag){
 X <- model.matrix(formula,data)
 yy <- data$any_minus_share
 fit <- lm.fit(X,yy)
 stopifnot(fit$rank==ncol(X))
 blocks <- split(seq_len(nrow(X)),droplevels(data$p))
 pieces <- lapply(blocks,function(i){
  if(length(i)<=ncol(X))return(cbind(X[i,,drop=FALSE],yy[i]))
  q <- qr(X[i,,drop=FALSE],LAPACK=TRUE)
  cbind(qr.R(q)[,order(q$pivot),drop=FALSE],qr.qty(q,yy[i])[seq_len(ncol(X))])
 })
 Z <- do.call(rbind,pieces)
 B <- Z[,seq_len(ncol(X)),drop=FALSE]
 Y <- Z[,ncol(Z)]
 small <- lm(Y~B-1)
 stopifnot(max(abs(coef(small)-fit$coefficients))<1e-6)
 cluster <- rep(names(pieces),vapply(pieces,nrow,integer(1)))
 V <- clubSandwich::vcovCR(small,cluster=cluster,type="CR2")
 L <- matrix(as.numeric(colnames(X)=='a')-as.numeric(colnames(X)=='b'),nrow=1)
 colnames(L) <- names(coef(small))
 ci <- clubSandwich::linear_contrast(small,vcov='CR2',cluster=cluster,contrasts=L,p_values=TRUE)
 r2 <- 1-sum(fit$residuals^2)/sum((yy-mean(yy))^2)
 fstat <- (r2/(ncol(X)-1))/((1-r2)/(nrow(X)-ncol(X)))
 data.frame(model=tag,term=colnames(X),beta=100*coef(fit),se=100*sqrt(diag(V)),n=nrow(X),
     r2,F_ols=fstat,df1=ncol(X)-1,df2=nrow(X)-ncol(X),
     diff=100*drop(L%*%coef(small)),low=100*ci$CI_L,high=100*ci$CI_U,df=ci$df,row.names=NULL)
}
sens <- bind_rows(sensitivity(m,update(f,.~.-chronic_count),'no_count'),
                  sensitivity(m,update(f,.~.+partial),'unknown_flag'),
                  sensitivity(subset(m,!partial),f,'complete12'))
write_review(sens,'count_models')
