#!/usr/bin/env Rscript
# Additional exploratory decomposition after inspection of the four marginal rates.
source("scripts/tcm/rebuild_treatment_states.R",local=TRUE)
suppressPackageStartupMessages(library(dplyr))
z <- subset(sets$core8,n_valid>0)
z$age_raw_check <- z$age
# Unweighted linked observations, including records with incomplete covariates.
summary_table <- function(z){
  z |> group_by(year) |> summarise(n=n(),people=n_distinct(person_id),multiple=mean(n_valid>1),
    n_conditions=mean(n_valid),any=mean(any_tc),share=mean(tc),gap=mean(any_minus_share),
    chinese_only=mean(tc_only),both=mean(both),western_only=mean(wm_only),other=mean(other),none=mean(none),
    .groups="drop")
}
save_tab(summary_table(z),"monitoring")
resp <- subset(z,year %in% c(2011,2018))
resp$band <- pmin(4,resp$n_valid)
tab <- resp |> group_by(year,p,band) |> summarise(n=n(),any=sum(any_tc),share=sum(tc),.groups="drop")
save_tab(resp |> group_by(year,band) |> summarise(n=n(),any=mean(any_tc),share=mean(tc),.groups="drop"),"bands")
# Symmetric two-way decomposition of two end-wave means. Each entire province
# is sampled jointly at both time points, retaining repeats within provinces.
decomp <- function(data,weight){
  cells <- rowsum(as.matrix(data[c("n","any","share")])*weight[as.integer(data$p)],
                  data$year*10+data$band)
  stopifnot(nrow(cells)==8,all(cells[,1]>0))
  a <- cells[1:4,]; b <- cells[5:8,]
  pa <- a[,1]/sum(a[,1]); pb <- b[,1]/sum(b[,1])
  part <- function(i){
    ra <- a[,i]/a[,1]; rb <- b[,i]/b[,1]
    c(total=sum(rb*pb)-sum(ra*pa),mix=sum((pb-pa)*(ra+rb)/2),within=sum((pb+pa)*(rb-ra)/2))
  }
  u <- part(2); v <- part(3)
  c(any=u,share=v,gap=u-v)
}
K <- nlevels(tab$p)
set.seed(20261216)
point <- decomp(tab,rep(1,K))
boot <- replicate(4999,decomp(tab,tabulate(sample.int(K,K,TRUE),nbins=K)))
stopifnot(max(abs(boot[c(1,4,7),]-boot[c(2,5,8),]-boot[c(3,6,9),]))<1e-8)
save_tab(data.frame(term=names(point),estimate=100*point,lower=100*apply(boot,1,quantile,.025),
  upper=100*apply(boot,1,quantile,.975)),"decomposition")
# Check whether binary-vs-fractional divergence is visible in stable-ID panels.
paired <- resp |> group_by(person_id) |> filter(n()==2,n_distinct(year)==2) |> ungroup()
save_tab(summary_table(paired),"endpoints_same_people")
save_tab(summary_table(subset(z,n_unknown==0 & n_unresolved==0)),"complete_monitoring")
save_tab(summary_table(subset(sets$harm8,n_valid>0)),"harm_monitoring")
# Age 65 threshold: descriptive support only, not assignment or a causal RD.
save_tab(z |> filter(age_model>=62,age_model<68) |> group_by(year,age=floor(age_model)) |>
  summarise(n=n(),provinces=n_distinct(p),age_discordant=sum((age_model>=65)!=(.data$age_raw_check>=65),na.rm=TRUE),
    raw_observed=sum(!is.na(age_raw_check)),.groups="drop"),"policy_age_support")
# Official service activity outcomes, independent of CHARLS participants.
supply <- readr::read_tsv("results/tcm/province_year_contextual_covariates.tsv",show_col_types=FALSE)
work <- readr::read_tsv("results/tcm/province_year_tcm_physician_workload.tsv",show_col_types=FALSE)
m <- inner_join(supply,work,by=c("province","year")) |>
  mutate(a=value_per_10000_population_tcm_hospital_beds/sa,
    b=value_per_10000_population_comprehensive_hospital_beds/sb,
    w=value_per_10000_population_tcm_practicing_assistant_physicians/
      units(d$workforce,d$value_per_10000_population_tcm_practicing_assistant_physicians))
stopifnot(nrow(m)==124,!anyDuplicated(m[c("province","year")]))
admin <- function(v){
  m$y <- m[[v]]
  fit <- lm(y~a+b+w+log_gdp_per_capita_current_yuan+urban_population_percent+factor(province)+factor(year),
    data=m,na.action=na.fail)
  L <- matrix(0,4,length(coef(fit)),dimnames=list(c("tcm","general","physician","diff"),names(coef(fit))))
  L[1,"a"] <- L[2,"b"] <- L[3,"w"] <- 1
  L[4,] <- L[1,]-L[2,]
  tt <- linear_contrast(fit,vcov="CR2",cluster=m$province,contrasts=L,p_values=TRUE)
  data.frame(outcome=v,term=rownames(L),estimate=drop(L%*%coef(fit)),lower=tt$CI_L,upper=tt$CI_U,df=tt$df)
}
save_tab(bind_rows(lapply(c("physician_annual_outpatient_emergency_visits",
  "physician_annual_inpatient_bed_days"),admin)),"admin_workload")
# Additional checks on the two endpoint years. Same algebra under each sample definition.
sens <- function(label,r,weights=FALSE,cap=4){
  r <- subset(r,year %in% c(2011,2018) & n_valid>0)
  if(weights) r <- subset(r,is.finite(w)&w>0) else r$w <- 1
  r$band <- pmin(cap,r$n_valid)
  cells <- r |> group_by(year,band) |> summarise(n=sum(w),any=weighted.mean(any_tc,w),share=weighted.mean(tc,w),.groups="drop")
  stopifnot(nrow(cells)==2*cap)
  u <- head(cells,cap); v <- tail(cells,cap)
  a <- u$n/sum(u$n); b <- v$n/sum(v$n)
  data.frame(label,n1=sum(r$year==2011),n2=sum(r$year==2018),
    any_pp=100*sum(b*v$any-a*u$any),share_pp=100*sum(b*v$share-a*u$share),
    mix_pp=100*sum((b-a)*(u$any+v$any)/2),within_pp=100*sum((b+a)*(v$any-u$any)/2))
}
ss <- bind_rows(sens("main",z),sens("weight_eligible",subset(z,is.finite(w)&w>0)),
  sens("weighted",z,TRUE),sens("same_people",paired),sens("complete",subset(z,n_unknown==0&n_unresolved==0)),
  sens("harm8",sets$harm8),sens("alt_3plus",z,cap=3),sens("alt_5plus",z,cap=5),
  sens("extended12",sets$extended12),sens("allow_unknown",sets$relaxed8),
  bind_rows(lapply(levels(z$p),function(v) sens(paste0("omit_",v),subset(z,p!=v)))))
stopifnot(max(abs(ss$any_pp-ss$mix_pp-ss$within_pp))<1e-8)
save_tab(ss,"decomposition_checks")
h <- haven::read_dta(Sys.glob("data/raw/charls/downloads/harmonized/regular_waves/H_CHARLS_D_*.dta"),
  col_select=c("ID","ID_w1","r1arthrf","r1arthre"))
x <- subset(d,wave==1)
idx <- match(x$ID,h$ID_w1)
stopifnot(all(h$ID[idx]==x$harmonized_charls_id))
raw <- haven::read_dta(Sys.glob("data/raw/charls/downloads/wave1_2011/all_modules/health_status_and_functioning.dta"),
  col_select=tidyselect::matches("^da007_13_|^da010_13_s|^ID$"))
raw <- raw[match(x$ID,raw$ID),]
answered <- rowSums(as.matrix(raw[,grep("^da010",names(raw))])>0,na.rm=TRUE)>0
save_tab(data.frame(raw=as.numeric(raw$da007_13_),harm=as.numeric(h$r1arthre[idx]),
  flag=as.numeric(h$r1arthrf[idx]),answered) |> count(raw,harm,flag,answered),"baseline_arthritis_check")
