# Independently reconstruct ADSL, ADAE and the safety table from packaged SDTM.
# This script uses base R and reads production outputs only to compare them.
local_library <- file.path(getwd(), ".r-library")
if (dir.exists(local_library)) .libPaths(c(local_library, .libPaths()))

study <- "CDISCPILOT01"
output <- "outputs"
read_output <- function(name) {
  read.csv(file.path(output, paste0(name, ".csv")), colClasses = "character",
           na.strings = "", check.names = FALSE)
}
save_output <- function(data, name) {
  write.csv(data, file.path(output, paste0(name, ".csv")), row.names = FALSE, na = "")
}
study_records <- function(data) {
  as.data.frame(data[data$STUDYID %in% study, , drop = FALSE])
}

dm <- study_records(pharmaversesdtm::dm)
ex <- study_records(pharmaversesdtm::ex)
ae <- study_records(pharmaversesdtm::ae)
subject_keys <- c("STUDYID", "USUBJID")
event_keys <- c(subject_keys, "AESEQ")
check_keys <- function(data, keys) {
  stopifnot(nrow(data) > 0L, all(keys %in% names(data)),
            !anyNA(data[keys]), !anyDuplicated(data[keys]))
}
check_keys(dm, subject_keys)
check_keys(ex, c(subject_keys, "EXSEQ"))
check_keys(ae, event_keys)
stopifnot(all(ex$USUBJID %in% dm$USUBJID), all(ae$USUBJID %in% dm$USUBJID))

complete_date <- function(value) {
  complete <- grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}($|T)", value)
  value[!complete] <- NA_character_
  as.Date(substr(value, 1L, 10L), format = "%Y-%m-%d")
}
flag_emergence <- function(in_safety, onset, first, last) {
  in_window <- onset >= first & onset <= last + 30L
  ifelse(in_safety, ifelse(in_window, "Y", "N"), "N")
}

# Verify inclusive boundaries and handling of partial dates and non-safety AEs.
first <- as.Date("2014-01-10")
last <- as.Date("2014-01-20")
onsets <- complete_date(c("2014-01-09", "2014-01-10", "2014-02-19",
                          "2014-02-20", "2014-02", "2014-01-10T08:00", NA))
stopifnot(identical(flag_emergence(c(rep(TRUE, 6L), FALSE), onsets, first, last),
                    c("N", "Y", "Y", "N", NA_character_, "Y", "N")))

ex$START_DATE <- complete_date(ex$EXSTDTC)
ex$END_DATE <- complete_date(ex$EXENDTC)
ex$ENDPOINT <- pmax(ex$START_DATE, ex$END_DATE, na.rm = TRUE)
eligible <- ex[!is.na(ex$START_DATE), , drop = FALSE]
by_subject <- split(seq_len(nrow(eligible)), eligible$USUBJID)
date_extreme <- function(dates, operation) {
  days <- vapply(by_subject, function(rows) as.numeric(operation(dates[rows])), numeric(1L))
  as.Date(unname(days[dm$USUBJID]), origin = "1970-01-01")
}

adsl <- dm[c(subject_keys, "AGE", "SEX", "RACE")]
adsl$TRT01P <- dm$ARM
adsl$TRT01A <- dm$ACTARM
adsl$TRTSDT <- date_extreme(eligible$START_DATE, min)
adsl$TRTEDT <- date_extreme(eligible$ENDPOINT, max)
adsl$SAFFL <- ifelse(is.na(adsl$TRTSDT), "N", "Y")

adae <- ae[c(event_keys, "AETERM", "AEDECOD", "AEBODSYS", "AESER", "AESEV", "AESTDTC")]
adae$ASTDT <- complete_date(adae$AESTDTC)
subject <- match(adae$USUBJID, adsl$USUBJID)
subject_fields <- c("TRT01A", "TRTSDT", "TRTEDT", "SAFFL")
adae[subject_fields] <- adsl[subject, subject_fields]
adae$TRTEMFL <- flag_emergence(adae$SAFFL == "Y", adae$ASTDT, adae$TRTSDT, adae$TRTEDT)

# Emit source EX keys for all rows tied at either exposure boundary.
ex_subject <- match(eligible$USUBJID, adsl$USUBJID)
eligible$FIRST_SOURCE <- eligible$START_DATE == adsl$TRTSDT[ex_subject]
eligible$LAST_SOURCE <- eligible$ENDPOINT == adsl$TRTEDT[ex_subject]
save_output(eligible[eligible$FIRST_SOURCE | eligible$LAST_SOURCE,
                     c(subject_keys, "EXSEQ", "EXSTDTC", "EXENDTC", "START_DATE",
                       "END_DATE", "ENDPOINT", "FIRST_SOURCE", "LAST_SOURCE")],
            "qc_exposure_trace")

record_key <- function(data, keys) do.call(paste, c(data[keys], sep = "\034"))
canonical <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x
}
compare_dataset <- function(name, expected, keys) {
  actual <- read_output(tolower(name))
  check_keys(actual, keys)
  stopifnot(identical(names(actual), names(expected)))
  expected_key <- record_key(expected, keys)
  actual_key <- record_key(actual, keys)
  stopifnot(setequal(expected_key, actual_key))
  actual <- actual[match(expected_key, actual_key), , drop = FALSE]

  differences <- lapply(names(expected), function(variable) {
    expected_value <- canonical(expected[[variable]])
    actual_value <- canonical(actual[[variable]])
    bad <- which(expected_value != actual_value)
    data.frame(expected[bad, keys, drop = FALSE], VARIABLE = rep(variable, length(bad)),
               PRODUCTION = actual_value[bad], INDEPENDENT = expected_value[bad])
  })
  save_output(do.call(rbind, differences), paste0("qc_", tolower(name), "_differences"))
  data.frame(DATASET = name, VARIABLE = names(expected), RECORDS_CHECKED = nrow(expected),
             MISMATCHES = vapply(differences, nrow, integer(1L)))
}
dataset_checks <- rbind(compare_dataset("ADSL", adsl, subject_keys),
                        compare_dataset("ADAE", adae, event_keys))
save_output(dataset_checks, "qc_dataset_checks")

# Sum independent participant indicators by treatment arm.
population <- adsl[adsl$SAFFL == "Y", c(subject_keys, "TRT01A")]
teae_rows <- which(adae$TRTEMFL == "Y")
serious_rows <- teae_rows[which(adae$AESER[teae_rows] == "Y")]
population$HAS_TEAE <- population$USUBJID %in% adae$USUBJID[teae_rows]
population$HAS_SERIOUS_TEAE <- population$USUBJID %in% adae$USUBJID[serious_rows]
save_output(population, "qc_safety_subjects")

counts <- rowsum(cbind(DENOM = rep(1L, nrow(population)),
                       N_TEAE = as.integer(population$HAS_TEAE),
                       N_SER = as.integer(population$HAS_SERIOUS_TEAE)),
                 population$TRT01A)
independent <- data.frame(TRT01A = rownames(counts), counts, row.names = NULL)
independent$PCT_TEAE <- 100 * independent$N_TEAE / independent$DENOM
independent$PCT_SER <- 100 * independent$N_SER / independent$DENOM

production <- read_output("ae_summary_r")
check_keys(production, "TRT01A")
stopifnot(identical(names(production), names(independent)),
          setequal(production$TRT01A, independent$TRT01A))
production <- production[match(independent$TRT01A, production$TRT01A), , drop = FALSE]
safety_checks <- do.call(rbind, lapply(names(independent)[-1L], function(metric) {
  value <- as.numeric(production[[metric]])
  expected <- independent[[metric]]
  tolerance <- if (startsWith(metric, "PCT_")) 1e-10 else 0
  data.frame(TRT01A = independent$TRT01A, METRIC = metric, PRODUCTION = value,
             INDEPENDENT = expected,
             MATCH = is.finite(value) & abs(value - expected) <= tolerance)
}))
save_output(safety_checks, "qc_safety_comparison")

# Reconcile event qualification with the packaged reference ADAE.
reference <- study_records(pharmaverseadam::adae)
check_keys(reference, event_keys)
stopifnot(setequal(record_key(adae, event_keys), record_key(reference, event_keys)))
reference <- reference[match(record_key(adae, event_keys), record_key(reference, event_keys)), ]
qc_teae <- adae$TRTEMFL %in% "Y"
ref_teae <- reference$TRTEMFL %in% "Y"
discrepant <- which(qc_teae != ref_teae)
partial_month <- grepl("^[0-9]{4}-[0-9]{2}$", adae$AESTDTC[discrepant])
ref_within_window <- reference$ASTDT[discrepant] >= adae$TRTSDT[discrepant] &
  reference$ASTDT[discrepant] <= adae$TRTEDT[discrepant] + 30L
explained <- ref_teae[discrepant] & partial_month & is.na(adae$ASTDT[discrepant]) &
  reference$ASTDTF[discrepant] %in% "D" &
  substr(as.character(reference$ASTDT[discrepant]), 1L, 7L) == adae$AESTDTC[discrepant] &
  ref_within_window %in% TRUE
save_output(data.frame(
  adae[discrepant, c(event_keys, "AESTDTC", "ASTDT", "TRTSDT", "TRTEDT", "TRTEMFL")],
  REF_ASTDT = reference$ASTDT[discrepant],
  REF_ASTDTF = reference$ASTDTF[discrepant],
  REF_TRTEMFL = reference$TRTEMFL[discrepant],
  EXPLAINED_BY_REFERENCE_DAY_IMPUTATION = explained
), "qc_reference_teae_details")
save_output(data.frame(
  CHECK = c("Reference TEAE events", "Independent TEAE events", "Discordant event flags",
            "Discordances with reference day imputation inside the window",
            "Unexplained discordances"),
  COUNT = c(sum(ref_teae), sum(qc_teae), length(discrepant),
            sum(explained), sum(!explained))
), "qc_reference_reconciliation")

if (any(dataset_checks$MISMATCHES != 0L) || !all(safety_checks$MATCH) || !all(explained)) {
  stop("Independent QC found discrepancies. Review the QC files in outputs/.")
}
cat(sprintf("PASS: %d ADSL records, %d ADAE records and %d safety cells checked.\n",
            nrow(adsl), nrow(adae), nrow(safety_checks)))
