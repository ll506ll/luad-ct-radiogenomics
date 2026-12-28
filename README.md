# CT density and the proliferation-high state of lung adenocarcinoma: analysis code

Code accompanying an exploratory, proof-of-concept radiogenomics study in public data.
It examines whether a single first-order CT density measure, `original_glcm_JointAverage`
(PyRadiomics), is associated with the proliferation-high expression state of lung
adenocarcinoma (subtypes S3 and S4 of Roh et al. 2022) compared with the terminal
respiratory unit state (TRU; S5), and describes the molecular context of that state.
The model is not intended for clinical use.

> **Naming.** The manuscript uses **proliferation-high** and **TRU**. In the code and
> result files the proliferation-high state is labelled `DepHigh`, its original working
> name; the two are equivalent.
>
> JointAverage belongs to the GLCM feature class, but it measures average (discretised)
> density and is interpreted as such, not as a texture feature.

Source images, segmentations, and expression matrices are **not** redistributed. Sources,
versions, and licences are listed in `DATA_SOURCES.md`. `results/` holds derived tables only.

## Repository layout
```
.
├─ README.md
├─ DATA_SOURCES.md          # data sources, versions, licences, citations
├─ LICENSE                  # MIT (code)
├─ LICENSE-CC-BY-4.0        # CC BY 4.0 (documentation, figures, derived tables; see Licence)
├─ requirements.txt         # Python dependencies
├─ params/
│  └─ Params_LUAD_CT.yaml   # frozen PyRadiomics parameters; do not edit
├─ code/                    # analysis scripts 01a-08d, numbered by analysis arm
│  ├─ figures/              # figure scripts (R)
│  └─ additional/           # sensitivity, post hoc, and external analyses
├─ protocols/               # dated, unregistered plans of the external analyses (original and translation)
└─ results/                 # derived tables, the locked model, and figure inputs
```

## How to run
1. Download the source data (`DATA_SOURCES.md`) and arrange them under one `DATA_ROOT`.
2. Set `DATA_ROOT` (or `ROOT`) at the top of each script; the placeholder is `SET_ME`.
3. Run the scripts in the order below. Scripts 02a-03f read and write intermediate files
   in the working directory; copy the files listed under **Results** to `results/`.

To redraw the figures only, skip these steps and see **Figures**.

### 01: Molecular labels (R)
- `01a_LayerA_A1_subtype_projector.R`: ssGSEA projector (highest-scoring subtype) and check against published TCGA labels
- `01b_LayerA_A2_project_imaging_cptac.R`: projection onto GSE103584 (imaging cohort) and CPTAC
- `01c_LayerA_A3_final_labels.R`: final labels and inclusion flags (after 01b, same R session)
- `01d_LayerA_A5_protein_mrna_bridge.R`: CPTAC protein-mRNA concordance (after 01b, same R session)

Projected labels are used for the imaging cohort only. TCGA and CPTAC analyses use the
labels published by Roh et al.

### 02: Imaging features (Python)
Run `02c` before `02a`.
- `02c_extract_ct_params.py`: CT acquisition parameters for every series
- `02a_match_seg_to_ct_series.py`: match each DICOM-SEG to the CT series it was drawn on
- `02b_extract_radiomics.py`: PyRadiomics extraction (88 patients, 107 features)
- `02d_build_RIDER_pairs.py`: RIDER test-retest pairs
- `02e_extract_RIDER_ICC.py`: RIDER ICC and list of stable features (96 of 107)

### 03: Modelling (Python, R)
Run `03g` before `03f`.
- `03a_merge_modeling_table.py`: build the modelling table
- `03b_model_nestedCV.py`: nested cross-validation (20 repeats, 5 outer and 5 inner folds)
- `03c_lock_model_v2_1SE.py`: lock the model with the one-standard-error rule; Platt-calibrated cross-validated predictions
- `03d_model_crosssite.py`: transfer between Stanford and VA
- `03e_crosssite_robustness.py`: down-sampling and within-site checks
- `03g_nonradiomics_baseline.py`: mean attenuation and volume as comparators
- `03f_calibration_dca.R`: calibration and decision-curve analysis
- `03h_incremental_JA_over_meanHU.py`: JointAverage added to mean attenuation

Four points matter when reading these results:
- The nested cross-validation estimates the performance of the whole modelling procedure,
  with features reselected in every training fold, not that of the locked single feature.
- Calibration and decision curves come from the L1 model at the locked penalty; pruning and
  standardisation used all 84 patients, so they may be optimistic.
- `drop_correlated` in 03b-03d compares a feature already removed with those after it. Preventing this gave an AUROC of 0.736
  instead of 0.742 (mean of single repeats 0.721 with both rules) and the same locked feature and coefficient
  (`same_fold_comparison.py`); the published rule is kept.
- Reconstruction-kernel analyses use the kernel of the segmented series
  (`seg_referenced_ct_params.csv`, from 02a).

### 04: Segmentation reproducibility (Python, R; Lung1)
- `04a_lung1_prep.py`, `04b_lung1_convert.py`: locate the Lung1 CT and structures and convert them to NIfTI
- `04c_eroded_voi_extract.py`: re-extraction after eroding each mask by one voxel
- `04d_eroded_voi_icc.R`: ICC(A,1) per feature

### 05: Bulk transcriptomics (R)
- `05a_repstress_signature.R`: replication-stress signatures and proliferation
- `05b_bio_density_proliferation_CPTAC.R`, `05c_bio_density_proliferation_TCGA.R`: GSVA Hallmark scores and key genes
- `05d_imaging_proliferation_corr.R`: CT density versus the proliferation metagene in the same tumours
  (reads the modelling table from `DATA_ROOT/imaging/modeling_table.csv`)

### 06: Single-cell and spatial transcriptomics (R)
- `06a_build_GSE131907_seurat.R`: build the lung adenocarcinoma object
- `06b_sc_malignant_cycling.R`: TOP2A+ and MKI67+ fractions by compartment
- `06c_sc_proliferation_RS.R`: module scores by cell type
- `06d_spatial_proliferation_RS.R`: proliferation versus local transcript density (Visium)

### 07: Drug sensitivity and genetic dependency (R)
- `07a_oncoPredict_gdsc2.R`, `07b_oncoPredict_ctrp2.R`: imputed drug sensitivity
- `07c_depmap_dependency.R`: DepMap CRISPR dependency versus proliferation, single genes and a post hoc composite of WEE1, ATR, and CHEK1

### 08: Survival (Python, R)
Run `08c` and `08d` first and place their outputs in `DATA_ROOT/Lung1/` and `DATA_ROOT/NSCLC-Radiogenomics/`.
Copies of both tables are in `results/`.
- `08c_extract_lung1.py`: density score and survival table for Lung1
- `08d_prepare_internal_survival.py`: density score and survival table for the internal cohort
- `08a_survival_signature.R`: Cox models and Kaplan-Meier curves
- `08b_survival_adjusted.R`: stage-adjusted Cox model (Lung1)

### Additional analyses (`code/additional/`)
Sensitivity, post hoc, and external analyses. Set `DATA_ROOT` as an environment variable or in the scripts, run from
the repository root, and keep the order given within each item. Outputs are written to `results/additional/`.
- `kernel_ggo_adjustment.py`: density-proliferation correlation and classification adjusted for volume, ground-glass category, kernel, sex, and contrast; power simulation
- `same_fold_comparison.py`: modelling procedure and simple logistic models in the same outer folds, with paired bootstrap
  differences; also the procedure with the alternative pruning rule (Table S13). The main measure is the AUROC of predictions
  averaged over repeats, with pairs of patients that have identical predictors counted as ties (reason in the script header)
- `robust_density.py`: mean and median attenuation as alternatives to JointAverage
- `external_correlation.py`; then `export_external_expression.py`, `infer_subtypes.R`, `external_classification.py`: Moffitt and MAASTRO cohorts of Grossmann et al. 2017
- `interval_sensitivity.py`: exclusion of patients with a long CT-to-surgery interval
- `subtype_centring_check.R`, `subtype_centroid_crosscheck.R`, `subtype_auroc.py`: sensitivity of the imputed labels to the subtyping method (Table S12)
- `label_sensitivity.py`: imputed labels and results with other imputation rules on one set of genes, after gene filtering,
  after median-centring, and without low-confidence labels (Tables 3 and S14); marker genes detected per tumour;
  needs `subtype_centring_check.R` output
- `projector_accuracy.R`: confusion tables of the projector against the published TCGA and CPTAC labels (Supplementary Methods S1)
- `model_stability.py`: metrics of single repeats of the nested cross-validation, features kept in each outer fold, bootstrap
  stability of the locked feature, AUROC by subgroup and institution, confidence intervals of the calibration measures
- `internal_survival_m_stage.R`: N and M categories of the internal cohort and the Cox model without M1 disease
- `_common.py`, `_grossmann.py`: helper functions, not run directly

## Figures
Run from the repository root, for example `Rscript code/figures/make_Fig2.R`. Inputs are read
from `results/`; TIFF (600 dpi) and PDF files are written to `figures/`. Set the environment
variables `FIG_IN` and `FIG_OUT` to use other folders. Fig 1 is a flow diagram and has no script.

| Script | Figure | Inputs in `results/` |
|---|---|---|
| `make_Fig2.R` | Fig 2: ROC, segmentation ICC, calibration | `nestedCV_oof_mean_per_patient.csv`, `eroded_voi_icc_results.csv`, `calibrated_oof_per_patient.csv`; writes `additional/nested_auroc_ci.csv` (AUROC with stratified bootstrap interval) |
| `make_Fig3.R` | Fig 3: ground-glass content, reconstruction kernel, adjusted odds ratios, external classification | `modeling_table_88.csv`, `ct_series_headers_88.csv`, `additional/confounding_lrt.csv`, `additional/external_classification.csv` |
| `make_Fig4.R` | Fig 4: proliferation programmes, density-proliferation association, CT cases | `CPTAC_` and `TCGA_GSVA_hallmark_DepHigh_vs_TRU.csv`, `imaging_proliferation_perTumor.csv`, `additional/imaging_proliferation_partial.csv`, `Fig4c_ct_cases.tif` |
| `make_FigS1.R` | Fig S1: cross-site behaviour | `crosssite_predictions.csv`, `additional/subgroup_auroc.csv` |
| `make_FigS2.R` | Fig S2: acquisition parameters | `modeling_table_88.csv`, `ct_series_headers_88.csv`, `imaging_proliferation_perTumor.csv`, `nestedCV_oof_mean_per_patient.csv` |
| `make_FigS3.R` | Fig S3: key genes, replication-stress signatures | `CPTAC_` and `TCGA_key_proliferation_genes.csv`, `repstress_results.csv` |
| `make_FigS4.R` | Fig S4: single-cell and spatial context | `sc_compartment_proliferation.csv`, `spatial_density_prolif_corr.csv` |
| `make_FigS5.R` | Fig S5: drug sensitivity, dependency, survival | `drug_mechanism_panel.csv`, `depmap_dependency_results.csv`, `surv_Lung1_51.csv` |
| `make_FigS6.R` | Fig S6: decision curve | `calibrated_oof_per_patient.csv`, `baseline_oof_per_patient.csv` |

The summary values of Fig S1c (from 03e) are entered in the script rather than read from a file.

## Results
| File | Produced by |
|---|---|
| `modeling_table_88.csv` | 03a (kernel and manufacturer of the segmented series) |
| `seg_referenced_ct_params.csv` | 02a |
| `ct_series_headers_88.csv` | DICOM headers of the segmented series |
| `contrast_agent_mapping.csv` | Each distinct Contrast/Bolus Agent entry, classified by hand (intravenous iodinated, oral) |
| `RIDER_ICC_results.csv`, `RIDER_stable_features.txt` | 02e |
| `nestedCV_oof_mean_per_patient.csv` | 03b |
| `signature_locked_v2.json` (locked model), `calibrated_oof_per_patient.csv` | 03c |
| `crosssite_predictions.csv` | 03d |
| `baseline_oof_per_patient.csv` | 03g |
| `eroded_voi_icc_results.csv` | 04d |
| `repstress_results.csv` | 05a (Fig S3b draws 95% intervals derived from the coefficient and its p value, n - 3 degrees of freedom) |
| `CPTAC_GSVA_hallmark_DepHigh_vs_TRU.csv`, `CPTAC_key_proliferation_genes.csv` | 05b (prefix added) |
| `TCGA_GSVA_hallmark_DepHigh_vs_TRU.csv`, `TCGA_key_proliferation_genes.csv` | 05c (prefix added) |
| `imaging_proliferation_perTumor.csv` | 05d |
| `sc_compartment_proliferation.csv` | 06b |
| `spatial_density_prolif_corr.csv` | 06d |
| `drug_mechanism_panel.csv` | 07a, 07b (compiled); the VE821 and MK-8776 rows were added from `Supplementary_Data_1.docx`, which gives the effect size only, so their other columns are NA |
| `depmap_dependency_results.csv` | 07c |
| `surv_Lung1_51.csv` | 08c (CC BY-NC 3.0) |
| `surv_internal88.csv` | 08d |
| `survival_signature_results.csv` | 08a |
| `survival_adjusted_results.csv` | 08b |
| `marker_symbol_to_entrez.csv` | marker symbols of Roh et al. Table S10 mapped to Entrez Gene with MyGene.info |
| `additional/` | scripts in `code/additional/` |
| `Fig4c_ct_cases.tif` | CT images of two NSCLC-Radiogenomics patients |
| `Supplementary_Data_1.docx` | complete GDSC2 (198) and CTRP2 (545) drug panels, both bulk cohorts |

## Requirements
- **R 4.4.2**: GSVA 2.0.7, limma 3.62.2, Seurat 5.5.0, SeuratObject 5.4.0, survival 3.8-3, ppcor 1.1,
  oncoPredict 1.2, data.table 1.18.4, irr, readxl, dplyr, pROC, tiff
- **Python 3**: pyradiomics 3.1.0, SimpleITK, pydicom, pydicom-seg, dcmrtstruct2nii,
  pingouin (< 0.6; later versions renamed the columns read by 02e), scikit-learn (< 1.10; the scripts use
  `penalty="l1"`), pandas, numpy, scipy; see `requirements.txt`

## Reproducibility
- Confidence intervals of adjusted odds ratios in the imaging cohort are profile-likelihood intervals; those in
  `external_classification.csv` are Wald intervals.
- Random seeds are fixed: 42 for data splits, resampling, single-cell, and spatial scripts, and 1 for the
  background sampling in 01d. The remaining scripts use no random numbers.
- The L1 logistic regression (liblinear) in 03b-03e has no seed of its own, so a rerun can differ slightly: reruns of the
  nested cross-validation gave out-of-fold AUROCs of 0.733 to 0.743. The predictions reported in the article (0.742) are
  `results/nestedCV_oof_mean_per_patient.csv`; `interval_sensitivity.py` and `model_stability.py` set the solver seed and reproduce 0.742.
- `params/Params_LUAD_CT.yaml` is the frozen extraction configuration and must not be changed; 02b and 02e set
  the same values inside the script, and 08c sets its resampling, interpolation, bin width, and mask label.
- Data versions, including the DepMap release, are recorded in `DATA_SOURCES.md`.

## Licence
- **Code** (all scripts and the parameter file): MIT, see `LICENSE`.
- **Documentation, figures, and derived tables**: CC BY 4.0, see `LICENSE-CC-BY-4.0`, except as below.
- **`results/surv_Lung1_51.csv`** and any other per-patient data derived from NSCLC-Radiomics (Lung1):
  [CC BY-NC 3.0](https://creativecommons.org/licenses/by-nc/3.0/), the licence of the source collection.
- Per-patient tables and CT images derived from NSCLC-Radiogenomics contain material from that collection
  ([CC BY 3.0](https://creativecommons.org/licenses/by/3.0/)); cite it as given in `DATA_SOURCES.md`.
- Source data remain under the terms of their providers.

## Citation
Please cite the associated article (details will be added on publication) and the archived release on Zenodo.
