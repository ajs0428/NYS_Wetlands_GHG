#!/bin/bash
#SBATCH --job-name=upscale_area
#SBATCH --partition=R256C128
#SBATCH --cpus-per-task=32
#SBATCH --mem=160G
#SBATCH --time=12:00:00

# --- CH4 upscaling step 1: wetland probability sums by HUC12 x ecoregion x NWI ---
# Runs R_Code_Analysis/GHG_Upscale_Area.R (see its header for steps and outputs).
#
#   cd /ibstorage/anthony/NYS_Wetlands_GHG
#   sbatch -o Data/Upscale/upscale_area_%j.out Shell_Scripts/submit_upscale_area.sh
#   sbatch --export=ALL,STEPS=test -o Data/Upscale/upscale_area_%j.out Shell_Scripts/submit_upscale_area.sh
#
# Resumable: the area step caches one CSV per HUC12 in Data/Upscale/cache/area_huc12/,
# so a resubmit only does the missing HUC12s. Delete that cache if the prediction
# set, the NWI coding or the ecoregion polygons change.
# ---------------------------------------------------------------------------
set -euo pipefail

PROJECT_ROOT=/ibstorage/anthony/NYS_Wetlands_GHG
STEPS="${STEPS:-test area}"
export NCORES="${NCORES:-${SLURM_CPUS_PER_TASK:-8}}"
export UPSCALE_TMP="${UPSCALE_TMP:-/workdir/$USER/tmp_upscale_area}"
mkdir -p "$UPSCALE_TMP"

# An active conda env's PROJ/GDAL paths point terra at an incompatible proj.db.
unset PROJ_LIB PROJ_DATA GDAL_DATA GDAL_DRIVER_PATH

cd "$PROJECT_ROOT"
echo "host $(hostname), $NCORES cores, steps: $STEPS, tmp $UPSCALE_TMP"
/programs/R-4.4.3/bin/Rscript R_Code_Analysis/GHG_Upscale_Area.R $STEPS
rm -rf "$UPSCALE_TMP"
