# SDTM traceability and independent QC

| Safety result | Immediate predecessor and rule | Path to SDTM |
|---|---|---|
| DENOM | Count ADSL subjects with SAFFL = Y within each TRT01A. Include subjects without events. | DM identifies the subject and actual treatment. EX establishes dated exposure and safety eligibility. |
| N_TEAE | Count each safety subject once per arm if any ADAE row has TRTEMFL = Y. | AE.AESTDTC supplies onset. EX supplies exposure boundaries through ADSL. |
| N_SER | Count each safety subject once per arm if any qualifying ADAE row also has AESER = Y. | The same AE row supplies both onset and seriousness. |
| PCT_TEAE and PCT_SER | Divide the corresponding numerator by DENOM and multiply by 100. | Use the numerator and denominator paths above. |

For example, placebo has 86 eligible ADSL subjects and 65 distinct subjects with a qualifying event in ADAE, giving 75.58% before display rounding.

| Local file | Review path |
|---|---|
| `outputs/qc_safety_subjects.csv` | Filter by actual arm. Each row contributes to the denominator. Boolean indicators identify numerator contributions. |
| `outputs/adae.csv` | Filter by the same study and subject, then join to SDTM AE using STUDYID, USUBJID, and AESEQ to verify onset and seriousness. |
| `outputs/adsl.csv` | Join to SDTM DM by STUDYID and USUBJID to verify subject attributes and actual treatment. |
| `outputs/qc_exposure_trace.csv` | Join to EX using STUDYID, USUBJID, and EXSEQ. FIRST_SOURCE and LAST_SOURCE flag the records supporting either exposure boundary, including ties. ENDPOINT is the row's candidate for last exposure date. |
| `outputs/qc_reference_teae_details.csv` | Review the source partial date, reference imputed date and flag, and exposure window for each reference difference. |

## Independent verification

[The QC script](../qc_independent.R) reconstructs ADSL and ADAE directly from DM, EX, and AE in base R. It calculates exposure bounds independently and sums subject-level event indicators by arm. It reads production CSVs at the comparison step. Checks cover source and output keys, all 25 specified fields, both inclusive window boundaries, incomplete onset dates, and all 15 safety cells. Counts must agree exactly and percentages within 0.0000000001 percentage points.

[Dataset field checks](../outputs/qc_dataset_checks.csv) · [Safety table comparison](../outputs/qc_safety_comparison.csv) · [Reference reconciliation](../outputs/qc_reference_reconciliation.csv)

The packaged reference classified 1,122 events as treatment-emergent and this project classified 1,116. In each of the six differences, SDTM has only a year and month. The reference marks the day as imputed with ASTDTF = D and its resulting date falls within this project's treatment-emergent window. This project's complete-date rule leaves those events unclassified.

For the underlying metadata and record linkage principles, see [CDISC ADaM traceability examples](https://www.cdisc.org/standards/foundational/adam/adam-examples-traceability-v1-0).
