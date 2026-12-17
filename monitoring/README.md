# Measuring Chinese medicine use in older adults

The analysis uses four CHARLS waves and provincial health statistics. It reconstructs contemporaneous disease and treatment responses, compares binary and fractional measures of use, decomposes endpoint changes and estimates resource associations. The analysis is exploratory. The previous capacity study is preserved under tag v1.0.5.

## Reproduction

Use an authorized local computer and a fresh working directory. Install R with haven, dplyr, readr, stringr, tidyr, tibble, tidyselect and clubSandwich, and Python 3 with matplotlib. Obtain authorized regular CHARLS files under data/raw/charls/downloads/wave1_2011/all_modules and analogously wave2_2013, wave3_2015 and wave4_2018. Include the health, health care, demographic and 2011 PSU modules. Place Harmonized CHARLS D under data/raw/charls/downloads/harmonized/regular_waves/H_CHARLS_D_Data.dta. No survey records or geographic lookup files are supplied. Keep all generated data and results local.

Run bash run.sh from the monitoring directory. The program builds a private province lookup with only the community key and province, links the public series, estimates the models and writes the endpoint and regression summaries under results/monitoring. The two analytical figures are in plots/monitoring. The 2021–23 wave is outside this analysis. Provincial tables carry their source URLs and vintage. The workload table covers government-run TCM hospitals. See docs/DATA_MANIFEST.tsv.

## Paired comparisons in v1.2.0

After the base models, run.sh executes scripts/tcm/compare_common_conditions.R. The extension requires the same inputs and software. Use R 4.1 or later for the native pipe. To repeat only the new step after a complete run, execute `Rscript scripts/tcm/compare_common_conditions.R` from this directory. The script writes 18 aggregate tables in results/monitoring/comparison/.

| Tables | Contents |
|---|---|
| waves, routing, paths, preload | Eligibility, treatment responses, and sensitivity to preloaded histories |
| cells, periods, province_intervals, all_linked | Counts of valid answers, changes within and across groups, and denominator checks |
| coverage, panel, common_roster, common_intervals, paired_checks, adjacent_pairs, equal_number | Follow-up, within-person changes, and fixed-count comparisons |
| counts, count_models, wild | Alternative adjustments for disease history and wild cluster bootstrap tests |

For each person, the common set contains only conditions with valid treatment answers in both years. Treatment may change. The gap is the change in any reported use minus the change in the mean share of conditions treated. The reduction compares gaps among the same people. Inspect the subgroup with at least two common conditions because the two measures coincide when only one condition is counted. The equal-number calculation averages over all subsets of the common set’s size from each wave, allowing condition identities to differ.

Paired percentile intervals use 4,999 draws of the earlier interview’s province. Restricted wild cluster tests use 9,999 draws with Webb weights. The seed is 20261216. These exploratory analyses use the same survey and do not identify causal effects. All generated outputs must remain in the authorized environment.

## Editable charts in v1.3.0

After running the workflow, use Python 3.9 or later with XlsxWriter 3.2.9 or later. From the monitoring directory run

```bash
python3 scripts/tcm/plot_survey_trends.py
```

The optional export reads aggregate TSV files and writes two single-sheet workbooks under `plots/monitoring/`. Cells supply the plotted points and the horizontal 95% confidence intervals.

* `survey_trends.xlsx` reads `results/monitoring/monitoring.tsv`. Each wave includes its own eligible respondents.
* `paired_gaps.xlsx` reads `results/monitoring/comparison/paired_checks.tsv`. Each group includes the same people in 2011 and 2018. The gap is the change in any use minus the change in the mean share treated, in percentage points. The reduction and its interval come directly from the paired bootstrap analysis. Columns F–H provide the distances from the estimate to each interval endpoint and the row coordinates.

The two workbooks complement the existing analytical figures. This optional step leaves the statistical workflow and its input requirements unchanged.
