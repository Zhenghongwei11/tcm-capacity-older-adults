x <- haven::read_dta("data/raw/charls/downloads/wave1_2011/all_modules/psu.dta",
  col_select=c("communityID","province"), encoding="GB18030")
x <- unique(data.frame(communityID=as.character(x$communityID),province=as.character(x$province)))
stopifnot(!anyDuplicated(x$communityID))
readr::write_tsv(x,"data/processed/charls/province_lookup.tsv")
