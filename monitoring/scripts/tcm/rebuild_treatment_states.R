#!/usr/bin/env Rscript
# Run from repository root. No record-level exports.
source("scripts/tcm/resource_inputs.R",local=TRUE)
out <- "results/monitoring"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
save_tab <- function(x,f) readr::write_tsv(x,file.path(out,paste0(f,".tsv")))
dxs <- c("dyslipidemia","chronic_lung","liver","heart","kidney","digestive","memory","arthritis",
         "hypertension","diabetes","cancer","stroke")
codes <- c(2,5,6,7,9,10,12,13,1,3,4,8)
states <- mapping <- subsets <- list()
for(wave in 1:4){
  path <- list.files(Sys.glob(sprintf("data/raw/charls/downloads/wave%d_*/all_modules",wave)),
    "^health_status_and_functioning[.]dta$",full.names=TRUE,ignore.case=TRUE)
  h <- haven::read_dta(path,col_select=tidyselect::matches("^da0(07|08|10|11|14|18|19)|^z(da00[78]|disease|diagnosed)|^ID$"))
  x <- d[d$wave==wave,]
  idx <- match(x$ID,h$ID)
  stopifnot(length(path)==1,!anyDuplicated(h$ID),!anyNA(idx),!anyDuplicated(x$ID))
  items <- list()
  for(j in 1:12){
    dx <- dxs[j]
    diag <- x[[paste0("chronic_dx_",dx)]]
    stem <- if(j<=8) sprintf(if(wave==4) "da010_w4_%d__s" else "da010_%d_s",codes[j]) else
      paste0(c("da011","da014","da018","da019")[j-8],if(wave==4) "_w4_s" else "s")
    last <- if(j<=8) 4 else c(3,4,6,6)[j-8]+(wave==4)
    opts <- c(seq_len(last),if(wave==4 && j<=8) 99)
    vars <- paste0(stem,opts)
    stopifnot(setequal(grep(paste0("^",stem,"[0-9]+$"),names(h),value=TRUE),vars))
    flags <- sapply(opts,function(k){
      a <- h[[paste0(stem,k)]]
      labs <- attr(a,"labels")
      word <- if(k==last) "None" else switch(as.character(k),"1"="Chinese","2"="Western","99"="Never",".")
      stopifnot(any(grepl(word,names(labs)[labs==k],ignore.case=TRUE)),all(is.na(a)|a %in% c(0,k)))
      a[idx] %in% k
    })
    key <- paste(wave,dx)
    mapping[[key]] <- data.frame(year=unique(x$year),condition=dx,variable=vars,value=opts,
      label=sapply(seq_along(opts),function(i){z <- attr(h[[vars[i]]],"labels"); names(z)[z==opts[i]][1]}),
      selected=colSums(flags),missing=sapply(h[vars],function(a) sum(is.na(a[idx]))))
    tc <- flags[,1]; wm <- flags[,2]; none <- flags[,last]
    other <- rowSums(flags[,seq_len(last-1),drop=FALSE])>0 & !tc & !wm
    active <- tc | wm | other
    denied <- if(99 %in% opts) flags[,ncol(flags)] else rep(FALSE,nrow(x))
    contradiction <- (active & none) | (denied & (active | none))
    # Determine survey routing independently of treatment. Self-awareness is
    # queried for hypertension and lung disease among the 12 mapped conditions.
    getdx <- function(prefix){
      v <- paste0(prefix,codes[j],"_")
      stopifnot(v %in% names(h))
      as.numeric(h[[v]][idx])
    }
    raw <- getdx("da007_")
    route <- ifelse(raw %in% 1:2,as.numeric(raw==1),NA_real_)
    if(wave %in% 2:3) {
      prior <- getdx("zda007_") %in% 1
      if(codes[j] %in% c(1,5)) prior <- prior | getdx("zda008_") %in% 1
      verify <- getdx("da007_w2_1_")
      newdx <- getdx("da007_w2_2_")
      # No positive prior flag + explicit disagreement indicates earlier disease.
      # Conflicting paths are left unresolved rather than selecting the positive.
      carried <- (prior & verify %in% 1) | (!prior & verify %in% 2)
      follow <- ifelse(carried,1,ifelse(newdx %in% 1:2,as.numeric(newdx==1),NA_real_))
      follow[carried & newdx %in% 2] <- NA
      route[is.na(raw)] <- follow[is.na(raw)]
    }
    if(wave==4) route[getdx("zdisease_") %in% 1] <- 1
    if(codes[j] %in% c(1,5)){
      self <- getdx("da008_")
      route[self %in% 1] <- 1
      route[self %in% 3 & !(route %in% 1)] <- NA
    }
    harm <- diag
    for(method in c("harmonized","route")){
    diag <- if(method=="route") route else harm
    dx_yes <- diag %in% 1
    dx_no <- diag %in% 0
    answer <- (active|none) & !contradiction & !denied
    ok <- dx_yes & answer
    mode <- ifelse(tc & wm,"both",ifelse(tc,"chinese_no_western",ifelse(wm,"western_no_chinese",
      ifelse(other,"other_only","none_listed"))))
    status <- dplyr::case_when(
      contradiction ~ "option_conflict", denied & dx_yes ~ "diagnosis_denied",
      denied ~ "never_reported", dx_no & answer ~ "negative_dx_with_answer",
      is.na(diag) & answer ~ "unknown_dx_with_answer", is.na(diag) ~ "unknown_dx_no_answer",
      dx_no ~ "negative_dx_no_answer", !answer ~ "diagnosed_no_answer", TRUE ~ mode)
    stopifnot(all(ok==(status %in% c("both","chinese_no_western","western_no_chinese","other_only","none_listed"))))
    check <- x[[paste0("condition_tcm_",if(j==12) "stroke_chinese_medicine" else dx)]]
    stopifnot(all(tc==check))
    acu <- if(j==12) flags[,4] else rep(FALSE,nrow(x))
    if(j==12) stopifnot(all(acu==x$condition_tcm_stroke_acupuncture_moxibustion))
    states[[paste(key,method)]] <- data.frame(method=method,year=unique(x$year),condition=dx,
      diagnosis=ifelse(is.na(diag),"unknown",ifelse(dx_yes,"yes","no")),status,
      raw_blank=rowSums(!is.na(h[idx,vars]))==0) |>
      dplyr::count(method,year,condition,diagnosis,status,raw_blank,name="items")
    if(method=="harmonized") harm_ok <- ok
    }
    items[[dx]] <- data.frame(ok,harm_ok,harm_yes=harm %in% 1,harm_unknown=is.na(harm),dx_yes,dx_missing=is.na(diag),answer,tc,wm,acu,none,
      tc_only=tc & !wm,wm_only=wm & !tc,both=tc & wm,other,
      unclear=dx_yes & !ok,permissive=answer & !dx_no)
  }
  mat <- function(v) sapply(items,function(e) e[[v]])
  stopifnot(all((rowSums(mat("tc")|mat("acu"))>0)==x$y))
  for(group in c("core8","extended12","relaxed8","harm8","harm12")){
    ix <- if(group %in% c("extended12","harm12")) 1:12 else 1:8
    harmonized <- startsWith(group,"harm")
    elig <- mat(if(harmonized) "harm_ok" else if(group=="relaxed8") "permissive" else "ok")[,ix]
    pos <- mat(if(harmonized) "harm_yes" else "dx_yes")
    unknown <- mat(if(harmonized) "harm_unknown" else "dx_missing")
    z <- x
    z$n_valid <- rowSums(elig)
    z$n_dx <- rowSums(pos[,ix])
    z$original_count <- z$chronic_count
    z$chronic_count <- rowSums(pos)
    z$chronic_count[rowSums(unknown)==12] <- NA
    z$n_unknown <- rowSums(unknown[,ix])
    z$n_unresolved <- rowSums(pos[,ix] & !elig)
    z$missing_share <- z$n_unresolved/z$n_dx
    for(v in c("tc","wm","tc_only","wm_only","both","other","none","acu")){
      z[[v]] <- rowSums(elig & mat(v)[,ix])/z$n_valid
    }
    z$tc_or_acu <- rowSums(elig & (mat("tc") | mat("acu"))[,ix])/z$n_valid
    z$any_tc <- as.numeric(z$tc>0)
    z$any_minus_share <- z$any_tc-z$tc
    z$paired <- z$tc-z$wm
    z$lo <- rowSums(elig & mat("tc")[,ix])/z$n_dx
    z$hi <- z$lo+z$missing_share
    for(j in ix) {
      z[[paste0("mix",j)]] <- elig[,j]/z$n_valid
      z[[paste0("dmix",j)]] <- pos[,j]/z$n_dx
    }
    good <- which(z$n_valid>0)
    stopifnot(all(abs(with(z[good,],tc_only+wm_only+both+other+none)-1)<1e-8))
    if(group!="relaxed8") stopifnot(all(z$n_valid+z$n_unresolved==z$n_dx))
    subsets[[group]][[wave]] <- z
  }
}
sets <- lapply(subsets,function(u) do.call(rbind,u))
state <- dplyr::bind_rows(states)
stopifnot(all(tapply(state$items,state$method,sum)==36411*12))
save_tab(state,"states")
save_tab(dplyr::bind_rows(mapping),"option_codes")
flow <- lapply(names(sets),function(k) {
  z <- sets[[k]]
  z$set <- k
  z |> dplyr::group_by(set,year) |> dplyr::summarize(linked=dplyr::n(),diagnosed=sum(n_dx>0),
    dx_items=sum(n_dx),unresolved=sum(n_unresolved),valid_items=sum(n_valid),eligible=sum(n_valid>0),
    multi_valid=sum(n_valid>1),unknown_dx=sum(n_unknown),any_tc=mean(any_tc,na.rm=TRUE),
    tc=mean(tc,na.rm=TRUE),wm=mean(wm,na.rm=TRUE),none=mean(none,na.rm=TRUE),.groups="drop")
})
save_tab(dplyr::bind_rows(flow),"flow")
