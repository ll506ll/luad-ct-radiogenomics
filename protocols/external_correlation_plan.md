# Plan: external replication in the eLife dataset (Grossmann 2017), written before the outcomes were tested

*English translation of `external_correlation_plan_original_zh.md`. Notes added in translation are in square brackets.*

Time: 2026-12-23 15:01:23 UTC

Seen before this plan was written: table structure, feature names, units, numbers per histological type, and the agreement
of JointAverage with its theoretical formula. No correlation between imaging and genes had been seen.

## Data
- D1 (Moffitt), 129 adenocarcinomas; D2 (MAASTRO), 42 adenocarcinomas. Adenocarcinomas only. Analysed separately, then combined.
- Density feature JA* = GLCM_sumAvg / 2 (for a symmetric GLCM, sum average = 2 x joint average).
- Stored intensities carry an offset of 1024; cases with a mean above 1300 are treated as having a double offset, and a
  further 1024 is subtracted. JA* is insensitive to the offset and is not affected.
- Kernel and percentage ground-glass are not available. The gene table of the Roh projector (S10) is not at hand, so
  **proliferation-high / TRU cannot be assigned, and only the continuous correlation with proliferation is tested**.

## Endpoint
Proliferation score = mean of the standardised values of six genes, MKI67, TOP2A, CCNB1, CDK1, PCNA, and E2F1 (the key genes
listed in section 2.4 of the internal project notes; different from the metagene in Table S2 of the manuscript).
[Translator's note: the last remark in the plan is wrong. The metagene in Table S2 consists of the same six genes.]

## Criteria
- R1 (primary): partial Spearman correlation between JA* and the proliferation score, controlling for volume, in D1 > 0 with
  p < 0.05 -> "association replicated in an external cohort".
- R2: same direction (positive) in D2; p < 0.05 after fixed-effect combination of D1 and D2 (Fisher z).
- R3: in D1, still positive with p < 0.05 after excluding tumours suspected of containing ground-glass (median HU < -226;
  threshold from the Youden point for %GG = 0% vs > 0% in our own cohort, sensitivity 0.78, specificity 0.88) -> "not caused
  only by low-density components". This is a proxy and is not equivalent to adjustment for %GG.
- If R1 is not met, write "not replicated".

## Secondary (no decision attached)
Unadjusted rho; MKI67 alone; mean HU, median HU, minimum; further control for mean HU; further control for stage.
