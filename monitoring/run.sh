#!/bin/bash
set -euo pipefail
umask 077
mkdir -p data/processed/charls plots/monitoring
for s in prepare_province scan_charls_tcm_outcomes link_charls_tcm_core_density build_charls_covariates run_rebuilt_resource_models compare_monitoring_indicators estimate_monitoring_appendix compare_common_conditions; do
  Rscript "scripts/tcm/$s.R"
done
MPLBACKEND=Agg python3 scripts/tcm/plot_monitoring.py
