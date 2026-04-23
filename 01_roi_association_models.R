#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})

z_numeric <- function(x) {
  x <- as.numeric(x)
  ok <- is.finite(x)
  if (sum(ok) < 10L || sd(x[ok]) == 0) return(rep(NA_real_, length(x)))
  x[!ok] <- NA_real_
  as.numeric(scale(x))
}

log0_as_na_then_z <- function(x) {
  x <- as.numeric(x)
  x <- log(x)
  x[is.infinite(x)] <- NA_real_
  z_numeric(x)
}

fit_one_roi <- function(dt, outcome, exposure_logz, rhs_covariates) {
  rhs <- paste(c(paste0("`", exposure_logz, "`"), rhs_covariates), collapse = " + ")
  fml <- as.formula(paste0("`", outcome, "` ~ ", rhs))
  fit <- tryCatch(feols(fml, data = dt), error = function(e) NULL)
  if (is.null(fit)) return(NULL)

  sm <- tryCatch(summary(fit, vcov = "HC3"), error = function(e) NULL)
  if (is.null(sm) || !(exposure_logz %in% rownames(sm$coeftable))) return(NULL)

  ct <- sm$coeftable[exposure_logz, ]
  data.table(
    outcome = outcome,
    beta = unname(ct[1]),
    se = unname(ct[2]),
    t = unname(ct[3]),
    p = unname(ct[4]),
    ci_lower = unname(ct[1] - 1.96 * ct[2]),
    ci_upper = unname(ct[1] + 1.96 * ct[2]),
    n = nobs(fit)
  )
}

run_roi_scan <- function(inflammation_csv,
                         brain_csv,
                         covariate_csv,
                         output_dir,
                         exposures = c("wbc", "neut_count", "crp"),
                         id_col = "participant_id",
                         crp_col = "crp",
                         crp_exclusion = 10,
                         use_tiv = TRUE) {
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  inflammation <- fread(inflammation_csv)
  brain <- fread(brain_csv)
  covariates <- fread(covariate_csv)

  dt <- Reduce(function(x, y) merge(x, y, by = id_col, all = FALSE),
               list(brain, inflammation, covariates))

  if (crp_col %in% names(dt)) {
    dt <- dt[is.na(get(crp_col)) | as.numeric(get(crp_col)) < crp_exclusion]
  }

  outcome_cols <- setdiff(names(brain), id_col)
  dt[, (outcome_cols) := lapply(.SD, z_numeric), .SDcols = outcome_cols]

  base_covariates <- c(
    "age_centered", "age_centered_squared", "delta_years",
    "sex", "education", "smoking", "alcohol", "bmi", "townsend",
    "fasting_time", "season", "disease", "anti_inflammatory_medication",
    "assessment_center_baseline", "assessment_center_imaging"
  )
  if (use_tiv) base_covariates <- c(base_covariates, "total_intracranial_volume")
  base_covariates <- intersect(base_covariates, names(dt))

  all_results <- list()
  for (x in exposures) {
    if (!x %in% names(dt)) next
    x_logz <- paste0(x, "_logz")
    dt[, (x_logz) := log0_as_na_then_z(get(x))]

    res <- rbindlist(lapply(outcome_cols, function(y) {
      fit_one_roi(dt, y, x_logz, base_covariates)
    }), fill = TRUE)

    if (nrow(res) == 0) next
    res[, exposure := x]
    res[, exposure_transform := "log(x), log(0) as NA, then z-score"]
    res[, outcome_transform := "z-score within merged analysis sample"]
    res[, fdr_bh_within_exposure := p.adjust(p, method = "BH")]
    setorder(res, p)

    fwrite(res, file.path(output_dir, paste0("roi_scan_", x, ".csv")))
    all_results[[x]] <- res
  }

  combined <- rbindlist(all_results, fill = TRUE)
  if (nrow(combined) > 0) {
    combined[, fdr_bh_all_tests := p.adjust(p, method = "BH")]
    fwrite(combined, file.path(output_dir, "roi_scan_all_exposures.csv"))
  }

  invisible(combined)
}

if (identical(environment(), globalenv()) && !interactive()) {
  root <- Sys.getenv("PROJECT_ROOT", ".")
  run_roi_scan(
    inflammation_csv = file.path(root, "data", "inflammation_markers.csv"),
    brain_csv = file.path(root, "data", "brain_rois_dk_area_or_thickness.csv"),
    covariate_csv = file.path(root, "data", "covariates.csv"),
    output_dir = file.path(root, "results", "roi_association_models")
  )
}
