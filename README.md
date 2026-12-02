# CDISCPILOT01 clinical trial reporting in R

An R and Pharmaverse portfolio project that takes CDISC pilot study tabulations through analysis dataset derivation, safety and efficacy reporting, and quality control.

The pipeline derives scoped subject-level (ADSL) and adverse event (ADAE) datasets from DM, EX, and AE. It generates a baseline demographics table, an adverse-event summary and listing, and a descriptive ADAS-Cog efficacy table and figure. The repository contains aggregate outputs. Participant-level datasets, listings, and QC discrepancies are generated locally.

## Reproduce the analysis

Install R and run these commands from a local clone of this repository. The portfolio run used R 4.5.1.

```sh
Rscript --vanilla -e 'install.packages(c("admiral", "pharmaversesdtm", "pharmaverseadam", "dplyr", "haven", "ggplot2"), repos = "https://cloud.r-project.org")'
Rscript --vanilla run_pipeline.R
Rscript --vanilla qc_independent.R
```

In RStudio, you can install the same packages with `install.packages()` and source `run_pipeline.R` followed by `qc_independent.R` from the project directory. The script supports a project-local `.r-library` if you have one. On the first run it downloads the supplied ADADAS efficacy dataset from a pinned R Consortium commit. Package versions are recorded locally in `outputs/r_session.txt`.

## Results

| Actual treatment | Safety N | Participants with a TEAE | Participants with a serious TEAE |
|---|---:|---:|---:|
| Placebo | 86 | 65 (75.6%) | 0 (0.0%) |
| Xanomeline high dose | 72 | 68 (94.4%) | 1 (1.4%) |
| Xanomeline low dose | 96 | 84 (87.5%) | 2 (2.1%) |

[Demographics](outputs/demographics.csv) · [Safety summary](outputs/ae_summary_r.csv) · [Week 24 efficacy](outputs/week24_efficacy.csv) · [QC counts](outputs/qc_counts.csv)

![Observed ADAS-Cog change from baseline by planned treatment](outputs/efficacy.png)

## Analysis and quality control

- **Safety population:** Include subjects with a dated exposure record and group by actual treatment. Treatment starts on the first complete exposure start date and ends on the latest available start or end date among exposures with a complete start date.
- **Treatment-emergent adverse events (TEAEs):** Require a complete onset date from first exposure through 30 days after the final exposure date, inclusive. Leave missing or partial onset dates unclassified. Each participant counts at most once in each endpoint. Percentages use the full safety population of each arm.
- **Efficacy:** Summarize observed ADAS-Cog total score changes using the selected analysis record per visit in the intent-to-treat population, by planned arm. Display descriptive within-arm means and t-based 95% confidence intervals. The Week 24 table and longitudinal figure use observations available at each visit.
- **Reference checks:** Subject and event keys, safety population flags, and actual treatment assignments match the packaged Pharmaverse references. The portfolio rule leaves six events unclassified that the reference flags as treatment-emergent. The discrepancy listing is written locally.

## Specifications and independent QC

[ADSL specification](docs/adsl.md) · [ADAE specification](docs/adae.md) · [SDTM traceability](docs/traceability.md)

A separate base R implementation reconstructed 306 ADSL and 1,191 ADAE records from SDTM and matched production on all specified fields and all 15 safety summary cells. The packaged reference flags six additional events where it imputed the onset day. The traceability guide documents the source and analysis rules behind those differences.

[Dataset checks](outputs/qc_dataset_checks.csv) · [Safety comparison](outputs/qc_safety_comparison.csv) · [Reference reconciliation](outputs/qc_reference_reconciliation.csv)

## Data provenance

SDTM and reference ADaM datasets are from the [CDISC SDTM/ADaM Pilot Project](https://github.com/cdisc-org/sdtm-adam-pilot-project) via [pharmaversesdtm](https://pharmaverse.github.io/pharmaversesdtm/) and [pharmaverseadam](https://pharmaverse.github.io/pharmaverseadam/). The efficacy analysis uses supplied ADADAS from [R Consortium Submission Pilot 3](https://github.com/RConsortium/submissions-pilot3-adam-to-fda). The outputs are for portfolio demonstration.
