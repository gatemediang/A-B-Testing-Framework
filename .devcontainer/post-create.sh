#!/bin/bash
set -e
echo "▶ Installing R..."
sudo apt-get update -qq
sudo apt-get install -y r-base r-base-dev

echo "▶ Installing R packages..."
Rscript -e "install.packages(c('dplyr','tibble','readr','tidyr','jsonlite'), repos='https://cloud.r-project.org', quiet=TRUE)"

echo "▶ Generating dataset..."
mkdir -p data
Rscript r_analysis/generate_data.R
echo "✓ All done!"
