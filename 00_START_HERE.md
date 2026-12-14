# Zenodo archive — proposed release v1.0.0

Read README.md before executing. All original files and paths are preserved. The original PACKAGE_SHA256SUMS covers the original package; this guide is an addition.

## Execution order

| Step | Script (relative to archive root) | Purpose |
|---|---|---|
| 01 | `workflow/acquire.py` | Download and verify inputs |
| 02 | `workflow/check_samples.py` | Verify samples |
| 03 | `reconstruction/manifest.py` | Build discovery manifest |
| 04 | `reconstruction/analyze.R` | Factorial discovery, CAMERA, LOSO |
| 05 | `phase4/normalization.R` | Normalization sensitivity |
| 06 | `phase3/evaluate.py` | Beat AML and historical ReSisTrace evaluation |
| 07 | `workflow/verify_resistrace.py` | Correct ReSisTrace arm labels |
| 08 | `workflow/beat_attrition.py` | Complete-case audit |
| 09 | `phase4/audit.py` | Overlap and redundancy |
| 10 | `phase5b/sensitivity.py` | Matched random and alternative scores |
| 11 | `live_final/cv.py` | Nested grouped CV |
| 12 | `live_final/biology.py` | MYC and primary AML |
| 13 | `workflow/full_null_seeded.R` | Deterministic null simulation |
| 14 | `workflow/verify_results.py` | Numerical verification |
| 15 | `workflow/figures.py` | Generate nine figures |
| 16 | `workflow/tables.py` | Generate five tables and correction draft |

Run the master coordinator `PYTHON="$PWD/.venv/bin/python" Rscript run_all.R` after installing dependencies as described in README.md. Do not move scripts between directories. Historical manuscript build scripts are provenance, not part of the master execution.

## Before public release

- Review all files for permission to redistribute, especially third-party annotation and gene-set snapshots, manuscript drafts and reference outputs.
- Confirm author approval and code licensing; no new license is assigned here.
- Correct manuscript ReSisTrace arm labels using workflow/ReSisTrace_Corrected_Differences.csv.
- Review workflow/Manuscript_Corrections_For_Author_Review.docx and the audit report; disclose unresolved Beat AML independent-cohort discrepancy and distinguish historical from deterministic null simulations.
- This reorganization preserves the source archive; no analysis was rerun for this packaging step.
