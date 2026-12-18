#!/usr/bin/env bash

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
  CASE_DIR CASENAME SRC_DIR STOP_N RESUBMIT CHARGENUM 
  USER_NL_DIR USER_NL_FILE RES
  )
check_required_vars "${base_vars[@]}"

case_name=${CASE_DIR}/${CASENAME}

# change into cime directory
cd "${SRC_DIR}/cime/scripts" || { echo "ERROR: Failed to change directory to ${SRC_DIR}/cime/scripts"; exit 1; }

# create a new case
./create_newcase --case ${case_name} --compset ${COMPSET} --res ${RES} --project ${CHARGENUM} --run-unsupported
cd "${case_name}" || { echo "ERROR: Failed to change directory to ${case_name}"; exit 1; }

# copy user_nl_clm into the case
if [[ ! -f ${USER_NL_DIR}/${USER_NL_FILE} ]]; then
  echo "ERROR: user_nl_clm file not found!"
  exit 1
fi
echo "Copying user_nl_clm from ${USER_NL_DIR}/${USER_NL_FILE}"
cp ${USER_NL_DIR}/${USER_NL_FILE} user_nl_clm

echo "Updating settings"

./xmlchange STOP_OPTION=nyears
./xmlchange REST_OPTION=nyears
./xmlchange STOP_N=${STOP_N}
./xmlchange REST_N=${STOP_N}
./xmlchange RESUBMIT=${RESUBMIT}

/xmlchange RUN_STARTDATE=1851-01-01
./xmlchange CLM_ACCELERATED_SPINUP=off
./xmlchange DATM_YR_START=1901
./xmlchange DATM_YR_END=1920
./xmlchange DATM_YR_ALIGN=1851


./xmlchange --subgroup case.run JOB_WALLCLOCK_TIME=12:00:00
./xmlchange --subgroup case.st_archive JOB_WALLCLOCK_TIME=00:30:00
echo "Done with xmlchanges"

./case.setup

# Generate namelists
./preview_namelists

# Build case
./case.build

# Submit case
#./case.submit

