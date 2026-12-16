#!/usr/bin/env Rscript
# Post hoc diagnostic. Run from project root, no changes to manuscript sources.
suppressPackageStartupMessages(library(clubSandwich))
path <- "results/tcm/person_wave_tcm_core_density_analysis.tsv"
d <- readr::read_tsv(path, show_col_types=FALSE, progress=FALSE)
d <- as.data.frame(d[which(d$main_model_age60), ])
d <- transform(d, p=factor(province_supply_key), t=factor(year),
  y=as.numeric(primary_condition_tcm_any), a=z_py_tcm_beds_per_10000,
  b=z_py_comprehensive_hospital_beds, workforce=z_py_tcm_physicians_per_10000,
  gdp=z_py_log_gdp, urban=z_py_urbanization, older=z_py_age_65_plus,
  w=respondent_weight_adjusted/ave(respondent_weight_adjusted,year,
    FUN=function(v) mean(v[v>0],na.rm=TRUE)))
# Keep the original SDs in every deletion. Derive and verify physical unit conversions.
units <- function(z, raw) {
  k <- sd(raw,na.rm=TRUE)/sd(z,na.rm=TRUE)
  stopifnot(is.finite(k),sd(raw-z*k,na.rm=TRUE)<1e-6)
  k
}
sa <- units(d$a,d$value_per_10000_population_tcm_hospital_beds)
sb <- units(d$b,d$value_per_10000_population_comprehensive_hospital_beds)
base <- y ~ a + age_model + I(age_model^2) + female + factor(education_group) +
  married_or_partnered + rural_community + agricultural_hukou + public_insurance +
  chronic_count + any_adl_limitation + poor_self_rated_health +
  factor(household_income_quartile) + p + t
both <- update(base, . ~ . + b)
ctx <- update(both, . ~ . + gdp + urban)
joint <- update(ctx, . ~ . + workforce)
