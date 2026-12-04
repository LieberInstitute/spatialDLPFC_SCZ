#!/bin/bash
# Run the Shi et al. (2026) perturbation enrichment analysis in order.
# Usage: bash run_all.sh   (from this folder; scripts resolve paths with here())
set -euo pipefail

cd "$(dirname "$0")"
mkdir -p logs

for script in \
  00-prep_shi_gene_sets.R \
  01-prep_our_rankings.R \
  02-fgsea_shi_sets_vs_our_rankings.R \
  03-plot_fgsea_shi_sets_vs_our_rankings.R \
  04-plot_gene_level_t.R; do
  echo "**** Running ${script} ****"
  date
  Rscript "${script}" > "logs/${script%.R}.txt" 2>&1
done

echo "**** All steps finished ****"
date
