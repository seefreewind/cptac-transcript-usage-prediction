# CPTAC transcript usage and protein abundance

Principal Transcript Usage and Protein Abundance Across Ten Cancer Proteogenomic Cohorts: In-Sample Explanatory Value and Out-of-Sample Predictive Performance

This independent repository extends the historical analysis with frozen internal predictive evaluation and numerical audits. It does not modify the historical repository or Zenodo record. Creator metadata use the project name, as requested.

## What the results support

Ten CPTAC cancer cohorts, 1,027 case-level matched tumors and 10,795 annotation candidates were studied. Original pooled mean partial R² was approximately 0.0248 (Literal A) and 0.0240 (Literal B). Native-support mean internal predictive ΔR² was −1942.692138 and −0.01471691733, respectively. All 20 native cancer-by-representation means were negative. The extreme A mean is driven by independently reproduced extrapolation and is not a typical-gene loss estimate. Common-support means were −0.00503592 and −0.014716917. Approximately 34% of evaluable genes had positive increments. These are frozen-model internal evaluations, not external validation, causal effects, isoform-specific abundance or protein functional loss.

Original S2 remains the 3,126-gene strict-common target. S2_DS3116 is the unchanged POST_HOC_NUMERICAL_STABILITY_SENSITIVITY, conditional on its selected membership. Historical failed inferences and NA remain preserved. Analytical null-excess is descriptive; synthetic HC2–Rademacher qualification does not establish full-target real-data empirical null calibration.

## Download and restore data

Clone this repository, then download every `reproducibility-data-*.zip` asset from [release v1.0.0](https://github.com/seefreewind/cptac-transcript-usage-prediction/releases/tag/v1.0.0) into its root. Extract each archive into the repository root, preserving relative paths. The archives are independent ZIP files, not binary split fragments. They contain matrices, prediction shards and complete gene-level, eligibility and failure records. `DATA_MANIFEST.tsv` maps every original payload to its location and SHA256. `ASSET_MANIFEST.tsv` checks the downloadable ZIPs.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python verify_payload.py
```

Missing files remain failures, never zeros. The verifier accepts `--available-only` to check a source-only checkout while explicitly counting unavailable asset payloads. Full verification requires all assets.

## Layout and reproducibility

- `phase0*`, `phase1a`, `phase1b`, `phase2a`, `phase2b`, `phase4c`: historical publicly released acquisition, explanatory analysis, annotation and figure sources, using their original relative paths. Lowercase historical `phase2a` is distinct from the later uppercase predictive `Phase2A`.
- `Journal_of_Proteomics_Revision/Phase1A*`: original target and deletion-stability analyses, members, failures and diagnostics.
- `Journal_of_Proteomics_Revision/Phase1B0*`: numerical kernels and finite synthetic method qualifications, preserving failed scenarios and frozen rules.
- `Journal_of_Proteomics_Revision/Phase2A`: frozen CV protocol, split definitions, raw predictors/processed protein outcomes, 100 prediction shards, complete eligibility/failed-unit and gene metrics.
- `Journal_of_Proteomics_Revision/Phase2A_R`: independent prediction reproduction, extreme-loss, support and final claim-evidence audits.
- `Journal_of_Proteomics_Revision/Phase3/code/final_figures.py`: frozen-result figure source. Historical paths remain part of provenance.

Read `Journal_of_Proteomics_Revision/Phase2A/PREDICTION_STORAGE_SCHEMA.md` for array axes, common-support overrides, bit-packed case masks and loss denominators. Read the frozen protocols before executing any analysis. `Phase2A/code/run.py` is the historical full-CV entry point; it checks frozen configuration/checkpoint hashes. Running historical analysis scripts may write into their phase outputs: rerun only in a separate working copy after reviewing output paths and original gates. No new CV or bootstrap was run during this publication task. Exact historical byte checks are location-dependent; original manifests retain their original local paths. `DATA_MANIFEST.tsv` is the portable payload integrity authority for this release.

The numerical fit can be imported without starting CV:

```python
import sys
sys.path.insert(0, 'Journal_of_Proteomics_Revision/Phase2A/code')
from core import fit, predict
# fit(raw_training_predictors, training_protein)
# predict(fitted_model, held_out_predictors)
# Predictor order: log2(G), principal-transcript proportion, WES purity, CNV.
```

For upstream reconstruction use `dataset_manifest.csv`, acquisition manifests and download scripts. Original LinkedOmicsKB bulk matrices and versioned GENCODE/Ensembl annotations remain upstream resources; this release contains only study-used processed inputs/derived records, not controlled-access sequencing or direct patient identifiers. Case codes are the public source's pseudonymous identifiers. Case-level support is not confirmed aliquot-level matching. RNA transformation, upstream protein normalization and purity-estimator provenance limitations remain unresolved and are documented in the historical protocols.

Per-repeat gene/eligibility/failure TSV shards duplicate the complete root aggregate files and are omitted; all complete aggregate records and predictions are retained. The omission list is in `OMITTED_DUPLICATE_RECORDS.json`. No filtering by effect size or sign was used for packaging.

## Licenses and provenance

Project-authored code: MIT (`LICENSE`). Original project-derived numerical results: CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). Reused public source measurements, annotations and source metadata retain upstream terms and attribution. This repository grants no additional rights over third-party data. Historical source release: https://github.com/seefreewind/cptac-transcript-usage-protein-abundance ; DOI https://doi.org/10.5281/zenodo.24279929 . This is an independent new repository, not a replacement historical version.

## Zenodo preservation

The matching complete archive is being deposited independently in Zenodo, including the source snapshot and all four GitHub release assets. A reserved DOI is not evidence of publication; consult the release notes for the verified published archive link. `.zenodo.json` supplies the project-name creator. GitHub automatic source-only ingestion must not be assumed to preserve the attached data files.
