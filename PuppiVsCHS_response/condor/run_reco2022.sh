#!/bin/bash
# HTCondor job: re-reconstruct one 2022 RAW file like the ntupler (reco2022_cfg.py), then run the
# CHS/PUPPI fill step on it locally. Only the small .npz is written to AFS; the RECO file is deleted.
#   run_reco2022.sh <RAW LFN> <tag> [maxEvents, default all]
RAW=$1; TAG=$2; MAXEV=${3:--1}
REPO=/afs/cern.ch/work/g/gkopp/2022_LLP_analysis/v5/CMSSW_13_2_0/src/cms_lpc_llp/Run3-HCAL-LLP-NTupler
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd "$REPO/../.." || exit 1
eval "$(scramv1 runtime -sh)"
WD=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "$WD" || exit 1
echo "host $(hostname)  start $(date)  raw $RAW"
cmsRun "$REPO/PuppiVsCHS_response/reco2022_cfg.py" inputFiles="$RAW" out="$WD/reco.root" maxEvents=$MAXEV > reco.log 2>&1
rc=$?
grep -E "TrigReport Events total|Exception|cms::Exception" reco.log | head -5
echo "cmsRun exit code $rc  $(date)"
[ $rc -ne 0 ] && { tail -n 40 reco.log; exit $rc; }
echo "$WD/reco.root" > reco.txt
cd "$REPO" || exit 1
python3 InspectPuppiVsCHS_response.py fill "$WD/reco.txt" --isData --jecTag Summer22_22Sep2023_RunCD_V3_DATA \
    --maxEv -1 --out "PuppiVsCHS_response/npz/reco2022D/resp_2022D_rereco_$TAG"
rc=$?
rm -f "$WD/reco.root"
echo "end $(date)  exit code $rc"
exit $rc
