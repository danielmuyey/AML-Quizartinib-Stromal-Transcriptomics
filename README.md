# Cytotechnology computational workflow

**Manuscript:** Stromal Context-Dependent Transcriptional Responses to Quizartinib in Acute Myeloid Leukemia: Internal Robustness and Limits of Cross-Cohort Generalization.

## Start here

1. Extract the archive into a writable directory. Run from the archive root. Tested environment: Linux x86-64, Debian 13, R 4.5.0, Python 3.13.14. Allow several GB for raw input downloads, extracted matrices, package installation and outputs. Internet and `curl` are needed for uncached public inputs. No credentials are needed for the released Beat AML files used here.
2. `python3 -m venv .venv && .venv/bin/python -m pip install -r workflow/requirements.lock.txt`
3. Install the R package versions in `workflow/debian-r-packages.lock.txt`. On Debian 13 with configured apt sources, `bash workflow/bootstrap_r_debian.sh` extracts the pinned packages without root. Export the printed `R_LIBS` value. The bootstrap is platform-specific; elsewhere install the same versions and confirm `edgeR`, `limma`, `locfit`, `statmod`, `Rcpp`, and `BiocGenerics` load. Package availability may vary across repositories. The lockfiles pin versions, not a container image digest.
4. `PYTHON="$PWD/.venv/bin/python" Rscript run_all.R`.

The default execution downloads missing matrices and clinical inputs, verifies SHA-256 against `workflow/Dataset_Manifest.csv`, and extracts diagnostic AML files. Public GEO annotation and HGNC snapshots are included to avoid metadata drift. `--skip-download` bypasses downloading, input hashing and TAR extraction; use it only once all files have been independently verified and extracted. The audit run used a checksum-verified pre-existing cache. A download step aborts on upstream changes and does not silently accept an updated cohort. Raw Beat AML and public expression archives are not redistributed. `workflow/Computational_Execution_Log.txt` is regenerated on each run; preserve a copy before rerunning. Tables, figures and verification reports are written under `workflow/`.

## Workflow order

1. Acquire and verify inputs; validate GEO sample titles, sample annotations, and count-table joins.
2. Fit edgeR discovery models, five contrasts, omission fits, response classes, and CAMERA. The legacy executable also reruns GSE107490 as a historical side output only; it is not used in any revised-manuscript result.
3. Refit normalization alternatives. Run Beat AML regressions, ReSisTrace and numerical checks, Beat AML attrition, Hallmark overlap, matched random scores, and alternative score sensitivity.
4. Run five-fold outer/four-fold inner patient-grouped ridge CV, MYC induction and donor-level primary AML pseudobulk.
5. Rerun 99 additive-null simulations with per-draw seeds. Recreate all nine figures and five publication tables; produce a correction draft without altering the archived manuscript.

Original analysis scripts retain their original paths and are marked in `workflow/Script_Provenance.csv`. Newly reconstructed wrappers are under `workflow/`; the historical original build files are archived separately. `workflow/reference_outputs/` is immutable comparison material; outputs elsewhere are regenerated. Raw biological inputs and prior manuscript-generation assets are not interchangeable with new analysis outputs.

## Scientific audit notes

- **ReSisTrace:** The historical `phase3/evaluate.py` calculates the correct sample-keyed pseudobulk scores but transposes quizartinib and midostaurin when assigning ordered display labels to the differences table. The audit uses a separate streaming implementation keyed by GSM-linked arm names. Use `workflow/ReSisTrace_Corrected_Differences.csv` for publication. Corrected full score differences are DMSO +0.682, quizartinib +0.555 and midostaurin +0.666. The conclusion is unchanged: neither exceeds the vehicle contrast, and the arm comparisons are descriptive. The historical activity log and source file are retained unmodified.
- **Beat AML:** Applying the manuscript’s outcome, expression, AML clinical and complete-case rules gives 438 specimens/403 patients. The reported independent 444/409 reconstruction was not supplied with a script, release checksum, or specimen IDs. The six-case difference cannot be assigned to a specific exclusion or reconciled from totals alone. `Beat_AML_Attrition.csv` records the observed exclusions and alternative covariate-completeness counts. Do not substitute 444/409 or assert a cause without a keyed comparison.
- **Additive null:** The historical 99-draw parallel script seeded the parent process, not explicit per-draw worker streams. The original 19/99 result is archived, not represented as an exact numerical rerun. The deterministic audited variant preserves the selection pipeline and establishes an explicit seed for each draw. Neither the old nor new simulation tests a conditional attenuation proportion among thousands of true interactions. Cross-platform differences in floating-point arithmetic or plotting fonts can change last digits or figure bytes.
- **Scope:** ReSisTrace, MYC induction, donor-level AML expression, and Beat AML are external evaluations or contextual controls, not independent replication of the medium-by-treatment experiment. No qPCR or new laboratory experiments are included. Figure styling/layout is regenerated from source values, not pixel-matched to embedded Word artwork.
- **Comparison scope:** The spreadsheet checks manuscript numeric anchors and compares entire archived result tables where available. It is not a claim that every numeral in a narrative, source citation, or graphic was machine extracted. Verify new layout and corrected figure/table numbers before resubmission.

If the independent complete-case specimen list becomes available, run `python workflow/beat_attrition.py independent_keys.csv`. The supplied CSV must contain `dbgap_subject_id` and `dbgap_rnaseq_sample` from the same Beat AML release. The optional report emits overlap counts only, not subject identifiers. A keyed comparison is needed before attributing the 444/409 discrepancy to any specific exclusion.

After a successful master run, `python workflow/audit_documents.py` regenerates the audit report and methods PDF from the execution log and verification matrix. The archival generation and packaging scripts are supplied as provenance; assembling the ZIP again is optional.
