#!/bin/bash
# Run the Deans et al. perturbation enrichment analysis in order (steps 00-05).
# Usage: bash run_all.sh   (from this folder; scripts resolve paths with here())
set -euo pipefail

cd "$(dirname "$0")"
mkdir -p logs

for script in \
  00-prep_deans_gene_sets.R \
  01-prep_our_rankings.R \
  02-fgsea_deans_sets_vs_our_rankings.R \
  03-plot_fgsea_deans_sets_vs_our_rankings.R \
  04-fgsea_our_sets_vs_deans_rankings.R \
  05-plot_fgsea_our_sets_vs_deans_rankings.R; do
  echo "**** Running ${script} ****"
  date
  Rscript "${script}" > "logs/${script%.R}.txt" 2>&1
done

# Reverse analysis with our DEGs at nominal p < 0.05
echo "**** Running 04/05 with nominal p < 0.05 ****"
date
Rscript 04-fgsea_our_sets_vs_deans_rankings.R p05 > logs/04-fgsea_our_sets_vs_deans_rankings_nomp05.txt 2>&1
Rscript 05-plot_fgsea_our_sets_vs_deans_rankings.R p05 > logs/05-plot_fgsea_our_sets_vs_deans_rankings_nomp05.txt 2>&1

echo "**** All steps finished ****"
date
