#!/bin/bash
# Final CHS-vs-PUPPI response plots for both eras. Run from the repo root after cmsenv:
#   bash PuppiVsCHS_response/make_plots.sh
R=PuppiVsCHS_response
D23=$R/npz/resp_2023D_data_strided.npz; M23=$R/npz/resp_2023BPix_sigMC.npz
D22=$R/npz/resp_2022D_rereco.npz;       M22=$R/npz/resp_2022_sigMC_MFF55.npz
python3 InspectPuppiVsCHS_response.py plot $D23 $M23 $D22 $M22 \
  --pair $D23:$M23 --pair $D22:$M22 \
  --legend "$D23=2023D data" \
  --legend "$M23=Summer23BPix signal MC (m\$_H\$=125, m\$_S\$=50 GeV)" \
  --legend "$D22=2022D data" \
  --legend "$M22=Summer22 signal MC (m\$_H\$=125, m\$_S\$=55 GeV)" \
  --outdir $R "$@"
