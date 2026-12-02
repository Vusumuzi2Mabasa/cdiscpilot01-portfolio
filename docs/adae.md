# ADAE specification

One record per SDTM AE event in CDISCPILOT01. The key is `STUDYID, USUBJID, AESEQ`. Filter AE to the study and link each row to one ADSL subject within the study. Output is `outputs/adae.csv` locally. Date fields are serialized as YYYY-MM-DD and missing values are blank.

| Field | Meaning | Type | Origin and derivation |
|---|---|---|---|
| STUDYID | Study identifier | Character | Copy AE.STUDYID. |
| USUBJID | Unique subject identifier | Character | Copy AE.USUBJID. |
| AESEQ | Event sequence number | Numeric | Copy AE.AESEQ. |
| AETERM | Reported event term | Character | Copy AE.AETERM. |
| AEDECOD | Coded event term | Character | Copy AE.AEDECOD. |
| AEBODSYS | Body system or organ class | Character | Copy AE.AEBODSYS. |
| AESER | Serious event indicator | Character | Copy AE.AESER. Use Y for the serious-event summary. |
| AESEV | Event severity | Character | Copy AE.AESEV for listing and review. |
| AESTDTC | Recorded onset date or datetime | Character | Copy AE.AESTDTC, including partial dates. |
| ASTDT | Analysis onset date | Date | Extract a complete calendar date from AESTDTC. Leave partial and missing dates blank. |
| TRT01A | Actual treatment | Character | Copy ADSL.TRT01A, originally from DM.ACTARM. |
| TRTSDT | First exposure date | Date | Copy ADSL.TRTSDT, derived from EX. |
| TRTEDT | Last exposure date | Date | Copy ADSL.TRTEDT, derived from EX. |
| SAFFL | Safety population flag | Character | Copy ADSL.SAFFL. |
| TRTEMFL | Treatment-emergent flag | Character | Set to N outside the safety population. For a safety subject, leave blank if ASTDT is missing. Otherwise set to Y when ASTDT is from TRTSDT through TRTEDT + 30 days, inclusive, and N outside that interval. |

The emergence rule uses event onset by calendar date. The serious-event endpoint requires a qualifying event with AESER equal to Y.
