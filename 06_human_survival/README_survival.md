# Stromal Meflin H-score and outcome (Supplementary Figure S2C, S2D; Table S7)

`km_meflin_hbdc.py` reproduces the survival analysis of the human extrahepatic
cholangiocarcinoma series: the cohort definition from the histological review,
Kaplan–Meier estimates for overall, disease-specific and recurrence-free
survival, and the Cox models reported in Supplementary Table S7.

## The clinical data are not distributed

The script reads two workbooks that are **not part of this repository**:

| file | contents |
|---|---|
| `HBDC_Meflin_edit.xlsx` | the histological review and the stromal Meflin H-scores |
| `HBDC_Meflin_add.xlsx`  | the clinicopathological variables |

They carry specimen accession numbers and patient-level clinical variables, so
they are held by the corresponding author and are available on reasonable
request, subject to the approvals under which the series was collected
(Ethics Committee of the Nagoya University Graduate School of Medicine,
approval no. 2017-0127-4).

The script is written so that the identifiers never reach an output: the last
section re-opens every file it has written and asserts that no accession string
appears in any of them, and it prints the result of that check.

## Running

```bash
python km_meflin_hbdc.py HBDC_Meflin_edit.xlsx HBDC_Meflin_add.xlsx
```

Both arguments default to those filenames in the working directory.
Requires pandas, numpy, lifelines and matplotlib.
