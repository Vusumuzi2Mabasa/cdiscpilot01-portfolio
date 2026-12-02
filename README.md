# CDISCPILOT01 clinical trial reporting in R

This R and Pharmaverse portfolio project derives subject-level (ADSL) and adverse event (ADAE) analysis datasets from the CDISC pilot study's demographics, exposure, and adverse-event domains (DM, EX, and AE). It reports safety by actual treatment and efficacy by planned treatment. The repository contains aggregate results. Participant-level datasets, listings, and quality control (QC) findings are generated locally.

## Results

### Safety by actual treatment

The safety population included 254 participants with a dated exposure record. Each participant was counted once per endpoint. Percentages use the safety population for the corresponding actual treatment arm.

| Actual treatment | Safety population, N | At least one treatment-emergent adverse event (TEAE), n (%) | At least one serious TEAE, n (%) |
|---|---:|---:|---:|
| Placebo | 86 | 65 (75.6%) | 0 (0.0%) |
| Xanomeline high dose | 72 | 68 (94.4%) | 1 (1.4%) |
| Xanomeline low dose | 96 | 84 (87.5%) | 2 (2.1%) |

[Baseline demographics](outputs/demographics.csv) · [Safety summary](outputs/ae_summary_r.csv)

### Week 24 efficacy by planned treatment

The endpoint was change from baseline in the Alzheimer's Disease Assessment Scale–Cognitive Subscale (ADAS-Cog) total score. The observed Week 24 analysis included 155 of 254 participants in the intent-to-treat population. The baseline-adjusted mean differences versus placebo were −0.88 points for low dose (95% CI −3.02 to 1.26) and −0.50 points for high dose (95% CI −2.77 to 1.77). Negative differences favor xanomeline. All nominal 95% confidence intervals included zero, and the direction of the point estimates varied across the missing-data sensitivity analyses.

[Week 24 treatment comparisons and missing-data sensitivity analysis](docs/week24_results.md) · [Treatment-effect estimates and 95% CIs](outputs/week24_treatment_effects.csv) · [Missing Week 24 assessments by arm](outputs/week24_missingness.csv) · [Descriptive Week 24 means](outputs/week24_efficacy.csv)

![Observed mean ADAS-Cog change from baseline by planned treatment and visit](outputs/efficacy.png)

## Analysis methods

- **Safety.** Define first exposure as the earliest complete exposure start date. Among records with a complete start date, define last exposure as the latest available start or end date. Classify adverse events as treatment-emergent when onset falls from first exposure through 30 days after last exposure, inclusive. For safety participants, leave events with missing or partial onset dates unclassified.
- **Efficacy.** Use selected observed assessments from the supplied ADADAS dataset. Fit a single baseline-adjusted analysis of covariance and estimate each dose contrast versus placebo. The sensitivity analysis uses multiple imputation conditional on baseline and planned arm, with additional scenarios that shift imputed active-arm outcomes in an unfavorable direction. Confidence intervals are nominal and unadjusted for multiplicity. The longitudinal figure presents descriptive within-arm means for participants with observed assessments at each visit.

## Specifications and independent QC

[ADSL specification](docs/adsl.md) · [ADAE specification](docs/adae.md) · [SDTM traceability](docs/traceability.md)

An independent base R implementation reconstructed 306 ADSL and 1,191 ADAE records from SDTM. It agreed with the primary implementation on all 25 specified fields and all 15 safety summary cells. The packaged reference classified six additional events as treatment-emergent after imputing an onset day. The analysis here leaves those events unclassified under the complete-date rule.

[QC counts](outputs/qc_counts.csv) · [Dataset checks](outputs/qc_dataset_checks.csv) · [Safety comparison](outputs/qc_safety_comparison.csv) · [Reference reconciliation](outputs/qc_reference_reconciliation.csv)

## Reproduce the analysis

Install R and run the following commands from the repository root. The analysis used R 4.5.1.

```sh
Rscript --vanilla -e 'install.packages(c("admiral", "pharmaversesdtm", "pharmaverseadam", "dplyr", "haven", "ggplot2"), repos = "https://cloud.r-project.org")'
Rscript --vanilla run_pipeline.R
Rscript --vanilla qc_independent.R
Rscript --vanilla week24_analysis.R
```

In RStudio, set the working directory to the repository root and source the scripts in the same order after installing the packages. The pipeline downloads the supplied ADADAS dataset from a pinned R Consortium commit on the first run and records package versions locally in `outputs/r_session.txt`. The scripts support a project-local `.r-library`.

## Data provenance

SDTM and reference ADaM datasets come from the [CDISC SDTM/ADaM Pilot Project](https://github.com/cdisc-org/sdtm-adam-pilot-project) via [pharmaversesdtm](https://pharmaverse.github.io/pharmaversesdtm/) and [pharmaverseadam](https://pharmaverse.github.io/pharmaverseadam/). The efficacy analysis uses the supplied ADADAS dataset from [R Consortium Submission Pilot 3](https://github.com/RConsortium/submissions-pilot3-adam-to-fda). The results are for portfolio demonstration.
