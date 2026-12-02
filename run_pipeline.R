local_library <- file.path(getwd(), ".r-library")
if (dir.exists(local_library)) .libPaths(c(local_library, .libPaths()))

library(dplyr)

study <- "CDISCPILOT01"
output <- "outputs"
dir.create(output, showWarnings = FALSE)
save_table <- function(data, name) {
  write.csv(data, file.path(output, paste0(name, ".csv")), row.names = FALSE, na = "")
}

dm <- filter(pharmaversesdtm::dm, STUDYID == study)
ex <- filter(pharmaversesdtm::ex, STUDYID == study)
ae <- filter(pharmaversesdtm::ae, STUDYID == study)
stopifnot(nrow(dm) > 0L, nrow(ex) > 0L, nrow(ae) > 0L,
          !anyNA(dm$USUBJID), !anyDuplicated(dm$USUBJID),
          !anyDuplicated(ae[c("USUBJID", "AESEQ")]),
          all(ex$USUBJID %in% dm$USUBJID), all(ae$USUBJID %in% dm$USUBJID))

dates <- function(x) admiral::convert_dtc_to_dt(x, highest_imputation = "n")
dose <- ex |>
  mutate(start = dates(EXSTDTC), end = dates(EXENDTC)) |>
  filter(!is.na(start)) |>
  group_by(USUBJID) |>
  summarize(TRTSDT = min(start), TRTEDT = max(c(start, end), na.rm = TRUE),
            .groups = "drop")

adsl <- dm |>
  transmute(STUDYID, USUBJID, AGE, SEX, RACE, TRT01P = ARM, TRT01A = ACTARM) |>
  left_join(dose, by = "USUBJID", relationship = "one-to-one") |>
  mutate(SAFFL = if_else(is.na(TRTSDT), "N", "Y"))

adae <- ae |>
  transmute(STUDYID, USUBJID, AESEQ, AETERM, AEDECOD, AEBODSYS,
            AESER, AESEV, AESTDTC, ASTDT = dates(AESTDTC)) |>
  left_join(select(adsl, USUBJID, TRT01A, TRTSDT, TRTEDT, SAFFL),
            by = "USUBJID", relationship = "many-to-one") |>
  mutate(TRTEMFL = case_when(
    SAFFL == "N" ~ "N",
    is.na(ASTDT) ~ NA_character_,
    ASTDT >= TRTSDT & ASTDT <= TRTEDT + 30 ~ "Y",
    TRUE ~ "N"
  ))

safety <- filter(adsl, SAFFL == "Y")
stopifnot(!anyNA(safety$TRT01A), all(nzchar(safety$TRT01A)),
          all(safety$TRTEDT >= safety$TRTSDT))
teae <- filter(adae, SAFFL == "Y", TRTEMFL == "Y")
counts <- distinct(teae, TRT01A, USUBJID) |>
  count(TRT01A, name = "N_TEAE")
serious_counts <- filter(teae, AESER == "Y") |>
  distinct(TRT01A, USUBJID) |>
  count(TRT01A, name = "N_SER")
summary <- count(safety, TRT01A, name = "DENOM") |>
  left_join(counts, by = "TRT01A") |>
  left_join(serious_counts, by = "TRT01A") |>
  mutate(N_TEAE = coalesce(N_TEAE, 0L), N_SER = coalesce(N_SER, 0L),
         PCT_TEAE = 100 * N_TEAE / DENOM, PCT_SER = 100 * N_SER / DENOM) |>
  arrange(TRT01A)
stopifnot(all(summary$N_SER <= summary$N_TEAE), all(summary$N_TEAE <= summary$DENOM))
save_table(summary, "ae_summary_r")
save_table(teae, "teae_listing")
save_table(adsl, "adsl")
save_table(adae, "adae")
save_table(safety |> group_by(TRT01A) |>
             summarize(N = n(), AGE_N = sum(!is.na(AGE)), AGE_MEAN = mean(AGE, na.rm = TRUE),
                       AGE_SD = sd(AGE, na.rm = TRUE), FEMALE_N = sum(SEX == "F", na.rm = TRUE),
                       .groups = "drop"), "demographics")

save_table(tibble(
  CHECK = c("DM records", "Safety subjects", "Source AE records", "Derived AE records",
            "Safety AE records with unknown onset", "TEAE records", "Distinct TEAE subjects"),
  COUNT = c(nrow(dm), nrow(safety), nrow(ae), nrow(adae),
            sum(adae$SAFFL == "Y" & is.na(adae$TRTEMFL)), nrow(teae),
            n_distinct(teae$USUBJID))
), "qc_counts")
# Compare shared keys and flags against the packaged Pharmaverse reference.
ref_adsl <- filter(pharmaverseadam::adsl, STUDYID == study)
ref_adae <- filter(pharmaverseadam::adae, STUDYID == study)
stopifnot(setequal(adsl$USUBJID, ref_adsl$USUBJID),
          nrow(anti_join(adae, ref_adae, by = c("USUBJID", "AESEQ"))) == 0L,
          nrow(anti_join(ref_adae, adae, by = c("USUBJID", "AESEQ"))) == 0L)
ref_pop <- select(ref_adsl, USUBJID, TRT01A, SAFFL)
pop_qc <- inner_join(adsl, ref_pop, by = "USUBJID", suffix = c("", "_REF"),
                     relationship = "one-to-one")
stopifnot(all(pop_qc$TRT01A == pop_qc$TRT01A_REF), all(pop_qc$SAFFL == pop_qc$SAFFL_REF))
flag_qc <- inner_join(select(adae, USUBJID, AESEQ, TRT01A, AESTDTC, ASTDT,
                             TRTSDT, TRTEDT, TRTEMFL),
                      select(ref_adae, USUBJID, AESEQ, TRTEMFL),
                      by = c("USUBJID", "AESEQ"), suffix = c("", "_REF"),
                      relationship = "one-to-one") |>
  mutate(FLAG_MATCH = coalesce(TRTEMFL == "Y", FALSE) ==
           coalesce(TRTEMFL_REF == "Y", FALSE))
save_table(filter(flag_qc, !FLAG_MATCH), "reference_teae_differences")

# Summarize the supplied ADADAS with observed records in the planned treatment arm.
efficacy_source <- "inputs/adadas.xpt"
if (!file.exists(efficacy_source)) {
  dir.create("inputs", showWarnings = FALSE)
  url <- paste0("https://raw.githubusercontent.com/RConsortium/submissions-pilot3-adam-to-fda/",
                "1af41d82f17ee00c62930137e33cebed4e59e25c/",
                "m5/datasets/rconsortiumpilot3/analysis/adam/datasets/adadas.xpt")
  download.file(url, efficacy_source, mode = "wb", quiet = TRUE)
}
efficacy <- haven::read_xpt(efficacy_source) |>
  filter(STUDYID == study, ITTFL == "Y", PARAMCD == "ACTOT", ANL01FL == "Y",
         AVISITN %in% c(8, 16, 24), is.na(DTYPE) | trimws(DTYPE) == "", !is.na(CHG))
stopifnot(nrow(efficacy) > 0L, !anyDuplicated(efficacy[c("USUBJID", "AVISITN")]))
efficacy_by_visit <- efficacy |>
  group_by(TRTP, AVISITN) |>
  summarize(N = n(), MEAN_CHG = mean(CHG), SD_CHG = sd(CHG), .groups = "drop") |>
  mutate(MARGIN = qt(0.975, N - 1) * SD_CHG / sqrt(N),
         CI_LOW = MEAN_CHG - MARGIN, CI_HIGH = MEAN_CHG + MARGIN) |>
  select(-MARGIN)
save_table(filter(efficacy_by_visit, AVISITN == 24), "week24_efficacy")
figure <- ggplot2::ggplot(efficacy_by_visit,
                         ggplot2::aes(AVISITN, MEAN_CHG, colour = TRTP)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey75") +
  ggplot2::geom_line() +
  ggplot2::geom_errorbar(ggplot2::aes(ymin = CI_LOW, ymax = CI_HIGH), width = 0.6) +
  ggplot2::geom_point() +
  ggplot2::scale_x_continuous(breaks = c(8, 16, 24)) +
  ggplot2::labs(title = "Observed ADAS-Cog change from baseline",
                subtitle = "CDISCPILOT01 | Mean and 95% confidence interval",
                x = "Analysis week", y = "Change in total score", colour = "Planned arm") +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave(file.path(output, "efficacy.png"), figure, width = 8, height = 4.8, dpi = 160)
capture.output(sessionInfo(), file = file.path(output, "r_session.txt"))
print(summary)
