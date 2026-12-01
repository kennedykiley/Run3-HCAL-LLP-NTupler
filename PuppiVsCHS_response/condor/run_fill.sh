#!/bin/bash
# HTCondor wrapper for `InspectPuppiVsCHS_response.py fill`; all arguments are passed through.
# Output (npz) is written straight to AFS, checkpointed after every input file.
REPO=/afs/cern.ch/work/g/gkopp/2022_LLP_analysis/v5/CMSSW_13_2_0/src/cms_lpc_llp/Run3-HCAL-LLP-NTupler
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd "$REPO/../.." || exit 1          # CMSSW_13_2_0/src
eval "$(scramv1 runtime -sh)"
cd "$REPO" || exit 1
echo "host $(hostname)  start $(date)  proxy ${X509_USER_PROXY}"
python3 InspectPuppiVsCHS_response.py fill "$@"
rc=$?
echo "end $(date)  exit code $rc"
exit $rc
