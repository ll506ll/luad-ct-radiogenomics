# DATA_SOURCES

All source data are public. Source images, segmentations, and expression matrices are **not**
redistributed in this repository. Download each dataset from the source below, place it under a local
`DATA_ROOT`, and set `DATA_ROOT` at the top of each script. Data remain under the terms of their providers.

Suggested folder layout (the paths used by the scripts that take `DATA_ROOT`):
```
DATA_ROOT/
├─ TCGA-LUAD/            data_mrna_seq_v2_rsem.txt, TCGA_labels.csv
├─ CPTAC-LUAD/           data_mrna_seq_rpkm.txt, data_protein_quantification.txt, CPTAC_labels.csv
├─ GSE103584/            GSE103584_R01_NSCLC_RNAseq.txt.gz
├─ GSE131907/            raw UMI matrix (.rds.gz), cell annotation (.txt.gz)
├─ E-MTAB-13530/         <sample>-filtered_feature_bc_matrix.h5, <sample>-spatial.tar
├─ NSCLC-Radiogenomics/  CT DICOM, DICOM-SEG, clinical CSV, surv_internal88.csv
├─ imaging/              modeling_table.csv (copy of results/modeling_table_88.csv, for 05d)
├─ RIDER/                CT DICOM, DICOM-SEG
├─ Lung1/                CT DICOM, RTSTRUCT/SEG, Lung1_LUAD_download_list.csv, clinical CSV, surv_Lung1_51.csv
├─ Grossmann2017/        elife-23421-fig2-data1.xlsx, elife-23421-fig2-data2.xlsx
├─ DepMap/               CRISPRGeneEffect.csv, OmicsExpressionProteinCodingGenesTPMLogp1.csv, Model.csv
├─ Roh2022/              can-22-0432_supplementary_tables_suppst1-st25.xlsx
├─ OncoSubtype/          luad_centroids.rda
├─ MSigDB/               h.all.v2024.1.Hs.symbols.gmt
└─ oncoPredict/Training Data/  GDSC2_* and CTRP2_* .rds
```

## Imaging

### #NSCLC-Radiogenomics (imaging cohort)
- **Source**: The Cancer Imaging Archive (TCIA), NSCLC Radiogenomics, Version 4; CT DICOM, DICOM-SEG, clinical CSV.
- **URL**: https://www.cancerimagingarchive.net/collection/nsclc-radiogenomics/
- **DOI**: https://doi.org/10.7937/K9/TCIA.2017.7hs46erv
- **Accessed**: June 2026; NBIA manifest `manifest-1781704810989.tcia`.
- **Licence**: CC BY 3.0.
- **Clinical file**: `NSCLCR01Radiogenomic_DATA_LABELS_2018-05-22_1500-shifted.csv` (site, ground-glass category, survival).
- **Prepared input for 08a**: `surv_internal88.csv` (id, score, time, event; 88 patients, 28 events), written by 08d and
  included in `results/`. `score` is JointAverage standardised with the frozen training values, (raw - 32.44) / 8.91;
  `time` is counted in days from CT to death or to the date last known alive.
- **Cite**: Bakr S et al (2017) Data for NSCLC Radiogenomics (Version 4), TCIA; Bakr S et al (2018) Sci Data 5:180202,
  https://doi.org/10.1038/sdata.2018.202.

### #RIDER (test-retest cohort)
- **Images**: TCIA, RIDER Lung CT, Version 3. https://doi.org/10.7937/K9/TCIA.2015.U1X8A5NR. Licence: CC BY 3.0.
- **Segmentations**: TCIA, RIDER-LungCT-Seg, Version 2. https://doi.org/10.7937/tcia.2020.jit9grk8. Licence: CC BY 3.0.
- **Accessed**: June 2026; segmentation manifest `RIDER-Lung-CT-RTSTRUCTS-DICOM-SEGS-Leonard-Wee-Feb-10-2020.tcia`.
- **Used**: 26 patients with paired test and retest segmentations on 1.25 mm lung-kernel series.
- **Cite**: Zhao B et al (2015) Coffee-break lung CT collection with scan images reconstructed at multiple imaging
  parameters (Version 3), TCIA; Zhao B et al (2009) Radiology 252:263-272, https://doi.org/10.1148/radiol.2522081593;
  Wee L, Aerts H, Kalendralis P, Dekker A (2020) RIDER Lung CT Segmentation Labels from: Decoding tumour phenotype by
  noninvasive imaging using a quantitative radiomics approach (Version 2), TCIA.

### #Lung1 (NSCLC-Radiomics; external survival and segmentation reproducibility)
- **Source**: TCIA, NSCLC-Radiomics, Version 4; CT DICOM, RTSTRUCT/SEG, clinical CSV.
- **URL**: https://www.cancerimagingarchive.net/collection/nsclc-radiomics/
- **DOI**: https://doi.org/10.7937/K9/TCIA.2015.PF0M9REI
- **Accessed**: June 2026; NBIA manifest `manifest-1781709181330.tcia`.
- **Licence**: CC BY-NC 3.0 (non-commercial). Per-patient data derived from it carry the same licence.
- **Clinical file**: `NSCLC-Radiomics-Lung1.clinical-version3-Oct-2019.csv`.
- **Patient list**: `Lung1_LUAD_download_list.csv` (51 lung adenocarcinomas; column `Case ID`).
- **Cite**: Aerts HJWL et al (2014) Data from NSCLC-Radiomics (Version 4), TCIA; Aerts HJWL et al (2014) Nat Commun 5:4006,
  https://doi.org/10.1038/ncomms5006.

### #Grossmann2017 (external Moffitt and MAASTRO cohorts)
- **Source**: figure 2 source data of Grossmann et al. 2017 (pre-extracted CT features and microarray expression):
  `elife-23421-fig2-data1.xlsx` (Moffitt), `elife-23421-fig2-data2.xlsx` (MAASTRO).
- **URL**: https://doi.org/10.7554/eLife.23421
- **Accessed**: December 2026.
- **Licence**: Creative Commons Attribution, as stated in the article.
- **Cite**: Grossmann P et al (2017) eLife 6:e23421.

## Expression and proteomics

### #TCGA-LUAD
- **Source**: cBioPortal, study `luad_tcga_pan_can_atlas_2018`; file `data_mrna_seq_v2_rsem.txt` (RSEM).
- **URL**: https://www.cbioportal.org/study/summary?id=luad_tcga_pan_can_atlas_2018
- **Accessed**: June 2026. Use the same copy for 01a, 05a, 05c, 07a, and 07b.
- **Labels**: `TCGA_labels.csv` (columns Samples, axis), prepared from Roh et al. 2022, Table S1. The analyses use the
  426 tumours with expression data (250 proliferation-high, 176 TRU).

### #CPTAC-LUAD
- **Source**: cBioPortal, study `luad_cptac_2020`; files `data_mrna_seq_rpkm.txt`, `data_protein_quantification.txt`.
- **URL**: https://www.cbioportal.org/study/summary?id=luad_cptac_2020
- **Accessed**: June 2026. The RPKM values are already on a log2 scale; 3.2% are missing.
- **Labels**: `CPTAC_labels.csv` (columns submitter_id_modified, axis), prepared from Roh et al. 2022, Table S14
  (26 proliferation-high, 56 TRU).

### #GSE103584 (RNA-seq of the imaging cohort)
- **Source**: GEO, `GSE103584_R01_NSCLC_RNAseq.txt.gz`.
- **URL**: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103584
- **Accessed**: June 2026.

### #GSE131907 (single-cell RNA-seq)
- **Source**: GEO; raw UMI matrix (`.rds.gz`) and cell annotation (`.txt.gz`).
- **URL**: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907
- **Accessed**: June 2026.

### #E-MTAB-13530 (Visium spatial transcriptomics)
- **Source**: ArrayExpress/BioStudies; five lung adenocarcinoma sections (P10, P15, P16, P24, P25; suffix `_T1`).
- **URL**: https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13530
- **Accessed**: June 2026.

## Subtype definitions and gene sets

### #Roh2022-supp
- **Source**: Roh W, Geffen Y, Cha H et al (2022) Cancer Res 82:3917-3931, supplementary tables S1 (TCGA labels),
  S10 (subtype marker genes), and S14 (CPTAC labels).
- **DOI**: https://doi.org/10.1158/0008-5472.CAN-22-0432
- The supplementary tables are not redistributed; obtain them from the publisher.

### #MSigDB-Hallmark
- **File**: `h.all.v2024.1.Hs.symbols.gmt` (50 Hallmark gene sets, v2024.1).
- **URL**: https://www.gsea-msigdb.org/gsea/msigdb

### #Wilkerson-centroids (Table S12 only)
- **Source**: lung adenocarcinoma centroids (bronchioid, magnoid, squamoid; 506 genes), file `luad_centroids.rda` in the R
  package OncoSubtype 1.0.0 (GPL-3; not redistributed).
- **URL**: https://github.com/DadongZ/OncoSubtype
- **Accessed**: December 2026.
- **Cite**: Wilkerson MD et al (2012) PLoS One 7:e36530, https://doi.org/10.1371/journal.pone.0036530.

## Cell lines

### #DepMap
- **Source**: DepMap Public **26Q1** (released 1 April 2026): `CRISPRGeneEffect.csv`,
  `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, `Model.csv`.
- **URL**: https://depmap.org/portal/download/all/
- **Licence**: DepMap-generated data are generally CC BY 4.0; check the entry of each file on the download page.
- **Cite**: DepMap, Broad (2026) DepMap Public 26Q1; Tsherniak A et al (2017) Cell 170:564-576.e16,
  https://doi.org/10.1016/j.cell.2017.06.010.

### #oncoPredict-training
- **Source**: oncoPredict training data (GDSC2, CTRP2), https://osf.io/c6tfx/.
- **Files**: `GDSC2_Expr (RMA Normalized and Log Transformed).rds`, `GDSC2_Res.rds`,
  `CTRP2_Expr (TPM, not log transformed).rds` (log2(x + 1) applied in 07b), `CTRP2_Res.rds`.
- **Package**: oncoPredict 1.2.
- **Cite**: Maeser D et al (2021) Brief Bioinform 22:bbab260, https://doi.org/10.1093/bib/bbab260.

## Provenance notes
- **07a, 07b**: the published scripts always run `calcPhenotype` from scratch. During the analysis, three of the four
  predictions reused a cache from the first run; an exact re-run of one cohort gave identical values (maximum absolute
  difference 0).
- **Feature extraction**: `params/Params_LUAD_CT.yaml` is the frozen configuration for all cohorts; 02b and 02e set the
  same values inside the script, and 08c sets its resampling, interpolation, bin width, and mask label.
- **Software versions**: see `README.md`.
