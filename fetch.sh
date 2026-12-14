#!/usr/bin/env bash
set -euo pipefail
for f in beataml_probit_curve_fits_v4_dbgap.txt beataml_waves1to4_norm_exp_dbgap.txt beataml_wv1to4_clinical.xlsx; do curl -fL --retry 2 "https://media.githubusercontent.com/media/biodev/beataml2.0_data/main/$f" -o "$f"; done
for arm in Control Quizartinib Midostaurin; do
 case $arm in Control) gsm=GSM9201962;; Quizartinib) gsm=GSM9201964;; Midostaurin) gsm=GSM9201966;; esac
 for part in UMIcounts cell_info; do f="${gsm}_proc_ReSisTrace_${arm}_pre_treatment_${part}.tsv.gz"; curl -fL "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9201nnn/$gsm/suppl/$f" -o "$f"; done
done
curl -fL https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt -o hgnc.tsv
sha256sum -c INPUT_SHA256SUMS
