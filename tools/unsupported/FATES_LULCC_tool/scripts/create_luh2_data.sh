#!/usr/bin/env bash

# hard-coded locations of CMIP LUH data - this shouldn't really change often
CMIP7_LUH_DIR=/glade/campaign/cesm/cesmdata/input4MIPs_raw/input4MIPs/CMIP7/CMIP/UofMD/UofMD-landState-3-1-1/land
STATIC_LUH_FILE=${CMIP7_LUH_DIR}/fx/Multiple/gn/v20250325/multiple-static_input4MIPs_landState_CMIP_UofMD-landState-3-1-1_gn.nc
STATES_FILE=${CMIP7_LUH_DIR}/yr/Multiple/gn/v20250325/multiple-states_input4MIPs_landState_CMIP_UofMD-landState-3-1-1_gn_0850-2024.nc
MANAGEMENT_FILE=${CMIP7_LUH_DIR}/yr/Multiple/gn/v20250325/multiple-management_input4MIPs_landState_CMIP_UofMD-landState-3-1-1_gn_0850-2024.nc
TRANSITIONS_FILE=${CMIP7_LUH_DIR}/yr/multiple-transitions/gn/v20250325/multiple-transitions_input4MIPs_landState_CMIP_UofMD-landState-3-1-1_gn_0850-2023.nc

# hard-coded locations of CLM5 data - also shouldn't change too often
GEOG_DIR=/glade/campaign/cesm/development/lmwg/thesis/collections/cesm_tools/clm5data/CLM5_CURRENT_GEOG_DEG025
FOREST_FILE=${GEOG_DIR}/CLM5_current_luhforest_deg025.nc
PASTURE_FILE=${GEOG_DIR}/CLM5_current_luhpasture_deg025.nc
OTHER_FILE=${GEOG_DIR}/CLM5_current_luhother_deg025.nc
CURRENT_SURF_FILE=${GEOG_DIR}/CLM5_current_surf_deg025.nc

if [ $# -lt 1 ]
then
  echo "ERROR: please specify config file"
  exit 1
fi
config_file="$1"

# source utility functions
source "$(dirname "$0")/common_utils"

# read and export config variables
read_config "$config_file"

# ensure required environment variables are set
base_vars=(
  SURDAT_DIR SURDAT_FILE TOOLS_SRC SPINUP_YEAR GRID_NAME
)
check_required_vars "${base_vars[@]}"

# ensure files can be found
surdat=${SURDAT_DIR}/${SURDAT_FILE}
files=( 
  "$surdat" "$STATIC_LUH_FILE" "$STATES_FILE" "$MANAGEMENT_FILE" "$TRANSITIONS_FILE"
  "$FOREST_FILE" "$PASTURE_FILE" "$OTHER_FILE" "$CURRENT_SURF_FILE"
)
check_files_exist "${files[@]}"

# change into cime directory
cd "${TOOLS_SRC}/src" || { echo "ERROR: Failed to change directory to ${TOOLS_SRC}/src"; exit 1; }

# create the LUH2 data
python -m landusedata luh2 ${SURDAT_DIR}/${SURDAT_FILE} ${STATIC_LUH_FILE} ${STATES_FILE} ${TRANSITIONS_FILE} ${MANAGEMENT_FILE}

# create secondary age class distribution file; USER, UPDATE WITH TODAY'S YYMMDD
./constantlanduse/calculate_luh2_secondary_agedist.py LUH2_timeseries_to_surfdata_0_261124.nc

# create luhpft dataset
python -m landusedata lupft ${SURDAT_DIR}/${SURDAT_FILE} ${STATIC_LUH_FILE} ${FOREST_FILE} ${PASTURE_FILE} ${OTHER_FILE} ${CURRENT_SURF_FILE}
