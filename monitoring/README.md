# Measuring Chinese medicine use in older adults

The analysis uses four CHARLS waves and provincial health statistics. It reconstructs contemporaneous disease and treatment responses, compares binary and fractional measures of use, decomposes endpoint changes and estimates resource associations. The analysis is exploratory. The previous capacity study is preserved under tag v1.0.5.

## Reproduction

Use an authorized local computer and a fresh working directory. Install R with haven, dplyr, readr, stringr, tidyr, tibble, tidyselect and clubSandwich, and Python 3 with matplotlib. Obtain authorized regular CHARLS files under data/raw/charls/downloads/wave1_2011/all_modules and analogously wave2_2013, wave3_2015 and wave4_2018. Include the health, health care, demographic and 2011 PSU modules. Place Harmonized CHARLS D under data/raw/charls/downloads/harmonized/regular_waves/H_CHARLS_D_Data.dta. No survey records or geographic lookup files are supplied. Keep all generated data and results local.

Run bash run.sh from the repository root. The program builds a private province lookup with only the community key and province, links the public series, estimates the models and writes the endpoint and regression summaries under results/monitoring. The two analytical figures are in plots/monitoring. The 2021–23 wave is outside this analysis. Provincial tables carry their source URLs and vintage. The workload table covers government-run TCM hospitals. See docs/DATA_MANIFEST.tsv.
