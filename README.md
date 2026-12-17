# Measuring Chinese medicine use among older adults in China

## Version 1.3.0 — editable charts for survey trends and paired comparisons

Archived software DOI for v1.3.0 — [10.5281/zenodo.25321963](https://doi.org/10.5281/zenodo.25321963).

This release adds an optional Excel export for the four survey waves and the within-person comparisons. The charts read two existing aggregate tables. The analysis, cohort definitions, and statistical estimates are unchanged from v1.2.0. See the [reproduction instructions](monitoring/README.md#editable-charts-in-v130).

## Version 1.2.0 — condition counts and paired comparisons

Archived software DOI for v1.2.0 — [10.5281/zenodo.25286107](https://doi.org/10.5281/zenodo.25286107).

This release adds within-person comparisons of treatment reports. It compares all valid answers at each interview with the same conditions answered at both interviews. It also holds the number of conditions fixed while averaging over all subsets of that size. The additional analyses examine changes in survey routing and the sensitivity of provincial resource estimates to disease history and cluster inference.

The [previous release, v1.1.0](https://doi.org/10.5281/zenodo.25270614), contains the underlying workflow.

The self-contained [monitoring workflow](monitoring/README.md) reconstructs condition-specific eligibility and treatment responses in four CHARLS waves. It compares measures of use, decomposes changes over time, and estimates exploratory associations with provincial resources and hospital activity. The workflow includes the full regression tables. It distributes code and public provincial inputs. All survey data and generated analysis outputs stay on the user's computer.

Install the dependencies in `environment.yml` or follow the monitoring README. Place authorized CHARLS inputs under `monitoring/data/raw/charls/`, following the layout in that README. From the repository root, run

```bash
cd monitoring
bash run.sh
```

Read the base tables under `monitoring/results/monitoring/` and the additional summaries in its `comparison/` subdirectory. The earlier scripts and tables outside this directory remain available for the original capacity analysis. The two workflows have independent data directories.

## Earlier capacity study (v1.0.5)

The [archived version](https://doi.org/10.5281/zenodo.22167985) preserves the earlier study. Its instructions below apply from the repository root.

This repository contains code, derived aggregate tables, and figure-generation files for a longitudinal study linking CHARLS 2011, 2013, 2015, and 2018 survey waves with official province-year traditional Chinese medicine (TCM) service-resource data.

### Study Scope

The analysis examines how provincial TCM and general hospital capacity were associated with reported TCM treatment use among older adults in China before COVID-19. It includes direct comparisons of resource coefficients within mutually adjusted contextual models. The public repository is designed to reproduce the reported tables and figures after authorized users place the restricted CHARLS files in the expected local directory.

### Data Access

CHARLS microdata are not redistributed here. Users must obtain CHARLS regular-wave and Harmonized CHARLS files through the official data portals and place them locally as described in `data/README.md`.

Official province-year TCM service-resource tables are public National Administration of Traditional Chinese Medicine statistical extracts. Derived provincial supply tables are included under `results/tcm/`.

### Quick Start

Install the R packages listed in `environment.yml`, then run:

```bash
bash scripts/reproduce_one_click.sh
```

The script checks for the expected CHARLS inputs, rebuilds the official supply and province-context tables, reruns the longitudinal models, and regenerates reported tables and publication figures.

### Repository Contents

- `scripts/`: analysis, model, table, and figure scripts.
- `results/tcm/`: aggregate derived tables and model summaries used by the figures and tables.
- `results/tcm/figure_source_data/`: source data for each figure panel.
- `plots/publication/`: earlier figure exports.
- `tables/`: earlier reported table set.
- `docs/`: public data manifest, figure provenance, table provenance, statistical decision rules, and compute notes.
- `data/`: access instructions and small public metadata tables used by extraction scripts.

### Reproduction Boundary

The repository excludes raw CHARLS files, row-level person-wave analytic tables, protected geography, and local-only linkage files. Reproducing individual-level model estimates requires access to CHARLS under the original data-use terms.

## Citation

Cite the archived version used for your analysis and cite CHARLS and the official statistical sources according to their source requirements.
