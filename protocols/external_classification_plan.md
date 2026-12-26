# External classification test in the eLife dataset: plan fixed in advance

*English translation of `external_classification_plan_original_zh.md`.*

Written: 2026-12-23 15:48:17Z. At that time no imaging feature had been compared with the inferred subtypes.

**Statement of what was already known**: the correlation of density features with a six-gene proliferation score had been seen
in the same data (D1, JA controlling for volume, rho = 0.231; D2, -0.017). This test is therefore not fully blinded, and a
positive direction is expected in D1.

## Labels (fixed, without looking at imaging)
- Method of the author's script: GSVA 2.0.0 `ssgseaParam` with default parameters, five marker-gene sets of Roh Table S10,
  highest score; S3/S4 = proliferation-high, S5 = TRU, S1/S2 excluded. The author used 2.0.7, a slightly different version.
- Marker genes mapped to Entrez with MyGene.info; hit rate 0.94-1.00 in the five sets (author's threshold 0.90).
- **Primary labels = scores on the original expression values (author's script unchanged)**: D1 43 vs 64, D2 20 vs 14.
- Sensitivity labels = scores after subtracting the cohort median of each gene (removes baseline differences between array
  probes): D1 47 vs 49, D2 19 vs 10.

## Primary analysis
- D1 (Moffitt) adenocarcinomas, primary labels, JA* = GLCM_sumAvg/2, fixed direction (higher values towards
  proliferation-high), AUROC, 95% CI from 2000 stratified bootstrap samples (seed 42).
- **Criterion: lower limit of the 95% CI > 0.5.** Meeting it means only that the association is reproduced with external
  inferred labels, not that it is independent of ground-glass or kernel.

## Secondary analyses (do not change the main conclusion)
1. D2 (MAASTRO), same method and criterion; the number of cases is small, so not meeting it is not a refutation.
2. AUROC of the two cohorts combined by strata (weighted by n1 x n0).
3. Adjustment for volume: logistic model, label ~ log(volume) +/- JA*; met if the likelihood-ratio test gives p < 0.05 and
   OR > 1; the AUROC of volume alone is also reported.
4. Mean HU and median HU in the same way (comparators).
5. Robustness: sensitivity labels; cases with the same label by both methods; cases with a score difference above the median;
   the "possibly solid" subset with median HU >= -226; exclusion of cases with corrected intensity offset.
6. Sensitivity and specificity at the threshold of the locked score (JA = 32.44, score 0), descriptive only: the features
   come from another extraction pipeline and the scale may not be transferable.

## What this test cannot answer
There is no %GG, no kernel, and no contrast information per case; the labels are inferred, not published ground truth.
