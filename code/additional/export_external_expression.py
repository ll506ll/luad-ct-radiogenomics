"""
export_external_expression.py
Writes the expression matrices of the external adenocarcinomas for infer_subtypes.R.

Input  : Grossmann et al. 2017 source data (DATA_ROOT/Grossmann2017)
Output : results/additional/external_expression_<cohort>.csv (intermediate; do not commit)
Run    : python code/additional/export_external_expression.py
"""
from _common import OUT
from _grossmann import FILES, load

for cohort in FILES:
    ex = load(cohort)[1]
    ex.to_csv(f"{OUT}/external_expression_{cohort}.csv")
    print(cohort, ex.shape)
