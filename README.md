# CT density and the proliferation-high state of lung adenocarcinoma: analysis code

Code accompanying an exploratory, proof-of-concept radiogenomics study in public data.
It examines whether a single first-order CT density measure, `original\_glcm\_JointAverage`
(PyRadiomics), is associated with the proliferation-high expression state of lung
adenocarcinoma (subtypes S3 and S4 of Roh et al. 2022) compared with the terminal
respiratory unit state (TRU; S5), and describes the molecular context of that state.
The model is not intended for clinical use.

> \*\*Naming.\*\* The manuscript uses \*\*proliferation-high\*\* and \*\*TRU\*\*. In the code and
> result files the proliferation-high state is labelled `DepHigh`, its original working
> name; the two are equivalent.
>
> JointAverage belongs to the GLCM feature class, but it measures average (discretised)
> density and is interpreted as such, not as a texture feature.

Source images, segmentations, and expression matrices are **not** redistributed. Sources,
versions, and licences are listed in `DATA\_SOURCES.md`. `results/` holds derived tables only.

## Repository layout

```
.
├─ README.md
├─ DATA\_SOURCES.md          # data sources, versions, licences, citations
├─ LICENSE                  # MIT (code)
├─ LICENSE-CC-BY-4.0        # CC BY 4.0 (documentation, figures, derived tables; see Licence)
├─ requirements.txt         # Python dependencies
├─ params/
│  └─ Params\_LUAD\_CT.yaml   # frozen PyRadiomics parameters; do not edit
├─ code/                    # analysis scripts 01a-08c, numbered by analysis arm
│  ├─ figures/              # figure scripts (R)
│  └─ additional/           # sensitivity, post hoc, and external analyses
└─ results/                 # derived tables, the locked model, and figure inputs
```

## How to run

1. Download the source data (`DATA\_SOURCES.md`) and arrange them under one `DATA\_ROOT`.
2. Set `DATA\_ROOT` (or `ROOT`) at the top of each script; the placeholder is `SET\_ME`.
3. Run the scripts in the order below. Scripts 02a-03f read and write intermediate files
in the working directory; copy the files listed under **Results** to `results/`.

To redraw the figures only, skip these steps and see **Figures**.

### 01: Molecular labels (R)

* `01a\_LayerA\_A1\_subtype\_projector.R`: ssGSEA projector (highest-scoring subtype) and check against published TCGA labels
* `01b\_LayerA\_A2\_project\_imaging\_cptac.R`: projection onto GSE103584 (imaging cohort) and CPTAC
* `01c\_LayerA\_A3\_final\_labels.R`: final labels and inclusion flags (after 01b, same R session)
* `01d\_LayerA\_A5\_protein\_mrna\_bridge.R`: CPTAC protein-mRNA concordance (after 01b, same R session)

Projected labels are used for the imaging cohort only. TCGA and CPTAC analyses use the
labels published by Roh et al.

### 02: Imaging features (Python)

Run `02c` before `02a`.

* `02c\_extract\_ct\_params.py`: CT acquisition parameters for every series
* `02a\_match\_seg\_to\_ct\_series.py`: match each DICOM-SEG to the CT series it was drawn on
* `02b\_extract\_radiomics.py`: PyRadiomics extraction (88 patients, 107 features)
* `02d\_build\_RIDER\_pairs.py`: RIDER test-retest pairs
* `02e\_extract\_RIDER\_ICC.py`: RIDER ICC and list of stable features (96 of 107)

### 03: Modelling (Python, R)

Run `03g` before `03f`.

* `03a\_merge\_modeling\_table.py`: build the modelling table
* `03b\_model\_nestedCV.py`: nested cross-validation (20 repeats, 5 outer and 5 inner folds)
* `03c\_lock\_model\_v2\_1SE.py`: lock the model with the one-standard-error rule; Platt-calibrated cross-validated predictions
* `03d\_model\_crosssite.py`: transfer between Stanford and VA
* `03e\_crosssite\_robustness.py`: down-sampling and within-site checks
* `03g\_nonradiomics\_baseline.py`: mean attenuation and volume as comparators
* `03f\_calibration\_dca.R`: calibration and decision-curve analysis
* `03h\_incremental\_JA\_over\_meanHU.py`: JointAverage added to mean attenuation

Three points matter when reading these results:

* The nested cross-validation estimates the performance of the whole modelling procedure,
with features reselected in every training fold, not that of the locked single feature.
* Calibration and decision curves come from the L1 model at the locked penalty; pruning and
standardisation used all 84 patients, so they may be optimistic.
* Reconstruction-kernel analyses use the kernel of the segmented series
(`seg\_referenced\_ct\_params.csv`, from 02a).

### 04: Segmentation reproducibility (Python, R; Lung1)

* `04a\_lung1\_prep.py`, `04b\_lung1\_convert.py`: locate the Lung1 CT and structures and convert them to NIfTI
* `04c\_eroded\_voi\_extract.py`: re-extraction after eroding each mask by one voxel
* `04d\_eroded\_voi\_icc.R`: ICC(A,1) per feature

### 05: Bulk transcriptomics (R)

* `05a\_repstress\_signature.R`: replication-stress signatures and proliferation
* `05b\_bio\_density\_proliferation\_CPTAC.R`, `05c\_bio\_density\_proliferation\_TCGA.R`: GSVA Hallmark scores and key genes
* `05d\_imaging\_proliferation\_corr.R`: CT density versus the proliferation metagene in the same tumours
(reads the modelling table from `DATA\_ROOT/imaging/modeling\_table.csv`)

### 06: Single-cell and spatial transcriptomics (R)

* `06a\_build\_GSE131907\_seurat.R`: build the lung adenocarcinoma object
* `06b\_sc\_malignant\_cycling.R`: TOP2A+ and MKI67+ fractions by compartment
* `06c\_sc\_proliferation\_RS.R`: module scores by cell type
* `06d\_spatial\_proliferation\_RS.R`: proliferation versus local transcript density (Visium)

### 07: Drug sensitivity and genetic dependency (R)

* `07a\_oncoPredict\_gdsc2.R`, `07b\_oncoPredict\_ctrp2.R`: imputed drug sensitivity
* `07c\_depmap\_dependency.R`: DepMap CRISPR dependency versus proliferation

### 08: Survival (Python, R)

Run `08c` first and place its output in `DATA\_ROOT/Lung1/`.

* `08c\_extract\_lung1.py`: density score and survival table for Lung1
* `08a\_survival\_signature.R`: Cox models and Kaplan-Meier curves
* `08b\_survival\_adjusted.R`: stage-adjusted Cox model (Lung1)

### Additional analyses (`code/additional/`)

Sensitivity, post hoc, and external analyses. Set `DATA\_ROOT` as an environment variable or in the scripts, run from
the repository root, and keep the order given within each item. Outputs are written to `results/additional/`.

* `kernel\_ggo\_adjustment.py`: density-proliferation correlation and classification adjusted for volume, ground-glass category, kernel, and sex; power simulation
* `robust\_density.py`: mean and median attenuation as alternatives to JointAverage
* `external\_correlation.py`; then `export\_external\_expression.py`, `infer\_subtypes.R`, `external\_classification.py`: Moffitt and MAASTRO cohorts of Grossmann et al. 2017
* `interval\_sensitivity.py`: exclusion of patients with a long CT-to-surgery interval
* `subtype\_centring\_check.R`, `subtype\_centroid\_crosscheck.R`, `subtype\_auroc.py`: sensitivity of the imputed labels to the subtyping method (Table S12)
* `\_common.py`, `\_grossmann.py`: helper functions, not run directly

## Figures

Run from the repository root, for example `Rscript code/figures/make\_Fig2.R`. Inputs are read
from `results/`; TIFF (600 dpi) and PDF files are written to `figures/`. Set the environment
variables `FIG\_IN` and `FIG\_OUT` to use other folders. Fig 1 is a flow diagram and has no script.

|Script|Figure|Inputs in `results/`|
|-|-|-|
|`make\_Fig2.R`|Fig 2: ROC, segmentation ICC, calibration|`nestedCV\_oof\_mean\_per\_patient.csv`, `eroded\_voi\_icc\_results.csv`, `calibrated\_oof\_per\_patient.csv`|
|`make\_Fig3.R`|Fig 3: proliferation programmes, density-proliferation association, key genes, CT cases, replication stress|`CPTAC\_` and `TCGA\_GSVA\_hallmark\_DepHigh\_vs\_TRU.csv`, `CPTAC\_` and `TCGA\_key\_proliferation\_genes.csv`, `imaging\_proliferation\_perTumor.csv`, `Fig3D\_ct\_cases.tif`, `repstress\_results.csv`|
|`make\_Fig4.R`|Fig 4: drug sensitivity, dependency, survival|`drug\_mechanism\_panel.csv`, `depmap\_dependency\_results.csv`, `surv\_Lung1\_51.csv`|
|`make\_FigS1.R`|Fig S1: cross-site behaviour|`crosssite\_predictions.csv`|
|`make\_FigS2.R`|Fig S2: acquisition parameters|`modeling\_table\_88.csv`, `ct\_series\_headers\_88.csv`, `imaging\_proliferation\_perTumor.csv`, `nestedCV\_oof\_mean\_per\_patient.csv`|
|`make\_FigS3.R`|Fig S3: decision curve|`calibrated\_oof\_per\_patient.csv`, `baseline\_oof\_per\_patient.csv`|
|`make\_FigS4.R`|Fig S4: single-cell and spatial context|`sc\_compartment\_proliferation.csv`, `spatial\_density\_prolif\_corr.csv`|

A few summary values are entered in the scripts rather than read from a file: Fig S1B-C
(from 03e) and the ground-glass-adjusted correlation in Fig 3B (from `kernel\_ggo\_adjustment.py`).

## Results

|File|Produced by|
|-|-|
|`modeling\_table\_88.csv`|03a (kernel and manufacturer of the segmented series)|
|`seg\_referenced\_ct\_params.csv`|02a|
|`ct\_series\_headers\_88.csv`|DICOM headers of the segmented series|
|`RIDER\_stable\_features.txt`|02e|
|`nestedCV\_oof\_mean\_per\_patient.csv`|03b|
|`signature\_locked\_v2.json` (locked model), `calibrated\_oof\_per\_patient.csv`|03c|
|`crosssite\_predictions.csv`|03d|
|`baseline\_oof\_per\_patient.csv`|03g|
|`eroded\_voi\_icc\_results.csv`|04d|
|`repstress\_results.csv`|05a|
|`CPTAC\_GSVA\_hallmark\_DepHigh\_vs\_TRU.csv`, `CPTAC\_key\_proliferation\_genes.csv`|05b (prefix added)|
|`TCGA\_GSVA\_hallmark\_DepHigh\_vs\_TRU.csv`, `TCGA\_key\_proliferation\_genes.csv`|05c (prefix added)|
|`imaging\_proliferation\_perTumor.csv`|05d|
|`sc\_compartment\_proliferation.csv`|06b|
|`spatial\_density\_prolif\_corr.csv`|06d|
|`drug\_mechanism\_panel.csv`|07a, 07b (compiled)|
|`depmap\_dependency\_results.csv`|07c|
|`surv\_Lung1\_51.csv`|08c (CC BY-NC 3.0)|
|`marker\_symbol\_to\_entrez.csv`|marker symbols of Roh et al. Table S10 mapped to Entrez Gene with MyGene.info|
|`additional/`|scripts in `code/additional/`|
|`Fig3D\_ct\_cases.tif`|CT images of two NSCLC-Radiogenomics patients|
|`Supplementary\_Data\_1.docx`|complete GDSC2 (198) and CTRP2 (545) drug panels, both bulk cohorts|

## Requirements

* **R 4.4.2**: GSVA 2.0.7, limma 3.62.2, Seurat 5.5.0, SeuratObject 5.4.0, survival 3.8-3, ppcor 1.1,
oncoPredict 1.2, data.table 1.18.4, irr, readxl, dplyr, pROC, tiff
* **Python 3**: pyradiomics 3.1.0, SimpleITK, pydicom, pydicom-seg, dcmrtstruct2nii, pingouin,
scikit-learn (< 1.10; the scripts use `penalty="l1"`), pandas, numpy, scipy; see `requirements.txt`

## Reproducibility

* Random seeds are fixed: 42 for modelling, single-cell, and spatial scripts, and 1 for the
background sampling in 01d. The remaining scripts use no random numbers.
* The L1 logistic regression (liblinear) in 03b-03e has no seed of its own, so a rerun can differ slightly: reruns of the
nested cross-validation gave out-of-fold AUROCs of 0.733 to 0.743. The predictions reported in the article (0.742) are
`results/nestedCV\_oof\_mean\_per\_patient.csv`; `interval\_sensitivity.py` sets the solver seed and reproduces 0.742.
* `params/Params\_LUAD\_CT.yaml` is the frozen extraction configuration and must not be changed; 02b and 02e set
the same values inside the script, and 08c sets its resampling, interpolation, bin width, and mask label.
* Data versions, including the DepMap release, are recorded in `DATA\_SOURCES.md`.

## Licence

* **Code** (all scripts and the parameter file): MIT, see `LICENSE`.
* **Documentation, figures, and derived tables**: CC BY 4.0, see `LICENSE-CC-BY-4.0`, except as below.
* **`results/surv\_Lung1\_51.csv`** and any other per-patient data derived from NSCLC-Radiomics (Lung1):
[CC BY-NC 3.0](https://creativecommons.org/licenses/by-nc/3.0/), the licence of the source collection.
* Per-patient tables and CT images derived from NSCLC-Radiogenomics contain material from that collection
([CC BY 3.0](https://creativecommons.org/licenses/by/3.0/)); cite it as given in `DATA\_SOURCES.md`.
* Source data remain under the terms of their providers.

## Citation

Please cite the associated article (details will be added on publication) and the archived release on Zenodo.

