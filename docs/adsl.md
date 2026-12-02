# ADSL specification

One record per SDTM DM subject in CDISCPILOT01, including screen failures. The key is `STUDYID, USUBJID`. Filter DM and EX to the study and link EX by subject within the study. Retain DM rows without dated exposure. Output is `outputs/adsl.csv` locally. Date fields are serialized as YYYY-MM-DD and missing values are blank.

| Field | Meaning | Type | Origin and derivation |
|---|---|---|---|
| STUDYID | Study identifier | Character | Copy DM.STUDYID. |
| USUBJID | Unique subject identifier | Character | Copy DM.USUBJID. |
| AGE | Age | Numeric | Copy DM.AGE. |
| SEX | Sex | Character | Copy DM.SEX. |
| RACE | Race | Character | Copy DM.RACE. |
| TRT01P | Planned treatment | Character | Copy DM.ARM. |
| TRT01A | Actual treatment | Character | Copy DM.ACTARM. Group safety outputs by this field. |
| TRTSDT | First exposure date | Date | Take the minimum complete calendar date from EX.EXSTDTC for the subject. Use no date imputation. |
| TRTEDT | Last exposure date | Date | For EX rows with a complete start date, take the maximum across start and complete end dates. When the end date is incomplete or missing, use that row's start date as its candidate. |
| SAFFL | Safety population flag | Character | Set to Y when TRTSDT is present and N otherwise. |

Both exposure dates are missing for subjects without a qualifying EX record. See the [traceability guide](traceability.md) for the source EX sequence numbers supporting each boundary.
