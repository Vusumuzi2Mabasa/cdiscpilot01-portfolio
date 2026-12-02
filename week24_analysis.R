# Week 24 analysis for the mock SAP. Run run_pipeline.R first to obtain ADADAS.
local_library <- file.path(getwd(), ".r-library")
if (dir.exists(local_library)) .libPaths(c(local_library, .libPaths()))

input <- "inputs/adadas.xpt"
if (!file.exists(input)) stop("Run run_pipeline.R first to obtain inputs/adadas.xpt.")
output <- "outputs"
dir.create(output, showWarnings = FALSE)
study <- "CDISCPILOT01"
arms <- c("Placebo", "Xanomeline Low Dose", "Xanomeline High Dose")

adadas <- as.data.frame(haven::read_xpt(input))
total <- subset(adadas, STUDYID == study & ITTFL == "Y" & PARAMCD == "ACTOT")
subjects <- unique(total[c("USUBJID", "TRTP")])
baseline <- subset(total, ABLFL == "Y" & is.finite(AVAL))
week24 <- subset(total, AVISITN == 24 & ANL01FL == "Y" &
                   (is.na(DTYPE) | trimws(DTYPE) == "") & is.finite(AVAL))

stopifnot(nrow(subjects) > 0L, !anyNA(subjects), !anyDuplicated(subjects$USUBJID),
          setequal(subjects$TRTP, arms), !anyDuplicated(baseline$USUBJID),
          !anyDuplicated(week24$USUBJID))
subjects <- subjects[order(subjects$USUBJID), ]
subjects$BASE <- baseline$AVAL[match(subjects$USUBJID, baseline$USUBJID)]
stopifnot(all(week24$USUBJID %in% subjects$USUBJID))
observed_match <- match(week24$USUBJID, subjects$USUBJID)
stopifnot(isTRUE(all.equal(week24$BASE, subjects$BASE[observed_match])),
          isTRUE(all.equal(week24$CHG, week24$AVAL - week24$BASE)))
subjects$WEEK24 <- week24$AVAL[match(subjects$USUBJID, week24$USUBJID)]
subjects$ARM <- factor(subjects$TRTP, levels = arms)
subjects$CHANGE <- subjects$WEEK24 - subjects$BASE
analysis <- subjects[is.finite(subjects$BASE), ]
observed <- is.finite(analysis$CHANGE)

availability <- do.call(rbind, lapply(arms, function(arm) {
  n_itt <- sum(subjects$ARM == arm)
  n_baseline <- sum(analysis$ARM == arm)
  n_observed <- sum(analysis$ARM == arm & observed)
  data.frame(PLANNED_ARM = arm, N_ITT = n_itt, N_BASELINE = n_baseline,
             N_OBSERVED_WEEK24 = n_observed, N_MISSING_WEEK24 = n_baseline - n_observed,
             PCT_MISSING_WEEK24 = 100 * (n_baseline - n_observed) / n_baseline)
}))
stopifnot(all(availability$N_OBSERVED_WEEK24 > 2), all(availability$N_MISSING_WEEK24 > 0))

contrast_terms <- paste0("ARM", arms[-1L])
fit_ancova <- function(data) {
  fit <- lm(CHANGE ~ ARM + BASE, data = data, na.action = na.fail)
  stopifnot(fit$rank == length(coef(fit)), df.residual(fit) > 0)
  list(estimate = unname(coef(fit)[contrast_terms]),
       variance = unname(diag(vcov(fit))[contrast_terms]), df = df.residual(fit))
}

result_rows <- function(label, delta, estimate, variance, df, n, m) {
  margin <- qt(0.975, df) * sqrt(variance)
  data.frame(ANALYSIS = label, DELTA_ACTIVE_MISSING = delta,
             CONTRAST = paste(arms[-1L], "vs Placebo"), N_ANALYZED = n,
             IMPUTATIONS = m, ESTIMATE = estimate, SE = sqrt(variance), DF = df,
             CI_LOW = estimate - margin, CI_HIGH = estimate + margin)
}
primary <- fit_ancova(analysis[observed, ])
primary_rows <- result_rows("Observed ANCOVA", NA_real_, primary$estimate, primary$variance,
                            primary$df, sum(observed), 0L)

# Fit arm-specific prediction models to observed changes and draw each missing
# change from the posterior predictive distribution under the normal linear model.
arms_with_rows <- split(seq_len(nrow(analysis)), analysis$ARM)
models <- lapply(arms_with_rows, function(rows) {
  seen <- rows[observed[rows]]
  missing <- rows[!observed[rows]]
  fit <- lm(CHANGE ~ BASE, data = analysis[seen, ], na.action = na.fail)
  df <- df.residual(fit)
  s2 <- deviance(fit) / df
  stopifnot(fit$rank == 2L, df > 0L, is.finite(s2), s2 > 0)
  list(missing = missing, x = model.matrix(~ BASE, analysis[missing, ]),
       beta = coef(fit), covariance_factor = chol(vcov(fit) / s2),
       df = df, residual_ss = deviance(fit))
})

m <- 500L
set.seed(2401, kind = "Mersenne-Twister", normal.kind = "Inversion")
imputations <- replicate(m, {
  change <- analysis$CHANGE
  for (model in models) {
    sigma <- sqrt(model$residual_ss / rchisq(1L, model$df))
    beta <- model$beta + sigma * drop(crossprod(model$covariance_factor, rnorm(2L)))
    change[model$missing] <- drop(model$x %*% beta) + rnorm(length(model$missing), sd = sigma)
  }
  change
})
stopifnot(all(is.finite(imputations)),
          all(imputations[observed, ] == analysis$CHANGE[observed]))

# Rubin total variance with the Barnard-Rubin degrees-of-freedom adjustment.
pool <- function(estimates, variances, df_complete) {
  between <- apply(estimates, 1L, var)
  extra <- (1 + 1 / ncol(estimates)) * between
  variance <- rowMeans(variances) + extra
  lambda <- extra / variance
  df_old <- (ncol(estimates) - 1) / lambda^2
  df_observed <- (df_complete + 1) / (df_complete + 3) * df_complete * (1 - lambda)
  list(estimate = rowMeans(estimates), variance = variance,
       df = 1 / (1 / df_old + 1 / df_observed))
}

# Reuse draws across scenarios to isolate the effect of delta. In normal
# regression, positive shifts represent worse ADAS-Cog changes.
shifted <- !observed & analysis$ARM != "Placebo"
sensitivity <- lapply(c(0, 2, 4), function(delta) {
  fits <- lapply(seq_len(m), function(i) {
    completed <- analysis
    completed$CHANGE <- imputations[, i] + delta * shifted
    fit_ancova(completed)
  })
  pooled <- pool(vapply(fits, function(fit) fit$estimate, numeric(2L)),
                 vapply(fits, function(fit) fit$variance, numeric(2L)), fits[[1L]]$df)
  label <- if (delta == 0) "MI under MAR" else "Delta-adjusted MI"
  result_rows(label, delta, pooled$estimate, pooled$variance, pooled$df, nrow(analysis), m)
})
effects <- do.call(rbind, c(list(primary_rows), sensitivity))
stopifnot(all(is.finite(effects$SE)), all(effects$CI_LOW < effects$ESTIMATE),
          all(effects$CI_HIGH > effects$ESTIMATE),
          all(availability$N_OBSERVED_WEEK24 + availability$N_MISSING_WEEK24 ==
                availability$N_BASELINE))
write.csv(availability, file.path(output, "week24_missingness.csv"), row.names = FALSE)
write.csv(effects, file.path(output, "week24_treatment_effects.csv"), row.names = FALSE, na = "")
print(availability, row.names = FALSE)
print(effects, row.names = FALSE)
