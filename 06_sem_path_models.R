#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(lavaan)
})

z_strict <- function(x) {
  x <- as.numeric(x)
  ok <- is.finite(x)
  if (sum(ok) < 10L || sd(x[ok]) == 0) return(rep(NA_real_, length(x)))
  x[!ok] <- NA_real_
  as.numeric(scale(x))
}

mean_z_index <- function(dt, cols) {
  mat <- as.matrix(dt[, ..cols])
  z <- apply(mat, 2, z_strict)
  rowMeans(z, na.rm = FALSE)
}

run_sem_model <- function(analysis_csv,
                          output_dir,
                          mediator_col = "inflammation",
                          prs_col = "prs",
                          brain_cols,
                          cognition_cols,
                          mental_health_cols,
                          covariates = character(0),
                          bootstrap_n = 5000) {
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  dt <- fread(analysis_csv)
  dt[, PRS_z := z_strict(get(prs_col))]
  dt[, Mediator_z := z_strict(log(as.numeric(get(mediator_col))))]
  dt[is.infinite(Mediator_z), Mediator_z := NA_real_]
  dt[, Brain_z := z_strict(mean_z_index(dt, brain_cols))]
  dt[, Cognition_z := z_strict(mean_z_index(dt, cognition_cols))]
  dt[, MentalHealth_z := z_strict(mean_z_index(dt, mental_health_cols))]

  keep_cols <- c("PRS_z", "Mediator_z", "Brain_z", "Cognition_z", "MentalHealth_z", covariates)
  sem_dt <- dt[, ..keep_cols]
  sem_dt <- sem_dt[complete.cases(sem_dt)]

  model <- paste0(
    "Mediator_z ~ a1*PRS_z", if (length(covariates)) paste0(" + ", paste(covariates, collapse = " + ")) else "", "\n",
    "Brain_z ~ b1*PRS_z + b2*Mediator_z", if (length(covariates)) paste0(" + ", paste(covariates, collapse = " + ")) else "", "\n",
    "Cognition_z ~ c1*PRS_z + c2*Mediator_z + c3*Brain_z", if (length(covariates)) paste0(" + ", paste(covariates, collapse = " + ")) else "", "\n",
    "MentalHealth_z ~ d1*PRS_z + d2*Mediator_z + d3*Brain_z + d4*Cognition_z", if (length(covariates)) paste0(" + ", paste(covariates, collapse = " + ")) else "", "\n\n",
    "ind_prs_mediator_brain := a1*b2\n",
    "ind_prs_mediator_brain_cognition := a1*b2*c3\n",
    "ind_prs_mediator_brain_cognition_mh := a1*b2*c3*d4\n",
    "ind_brain_cognition_mh := c3*d4\n"
  )
  writeLines(model, file.path(output_dir, "MODEL_lavaan.txt"))

  fit_mlr <- sem(
    model = model,
    data = sem_dt,
    estimator = "MLR",
    missing = "listwise",
    fixed.x = TRUE,
    meanstructure = TRUE
  )

  fit_boot <- sem(
    model = model,
    data = sem_dt,
    estimator = "ML",
    se = "bootstrap",
    bootstrap = bootstrap_n,
    missing = "listwise",
    fixed.x = TRUE,
    meanstructure = TRUE
  )

  writeLines(capture.output(summary(fit_mlr, standardized = TRUE, fit.measures = TRUE)),
             file.path(output_dir, "SEM_summary_MLR.txt"))
  writeLines(capture.output(summary(fit_boot, standardized = TRUE, ci = TRUE)),
             file.path(output_dir, "SEM_summary_bootstrap.txt"))

  paths <- as.data.table(standardizedSolution(fit_mlr, ci = TRUE))
  fwrite(paths, file.path(output_dir, "standardized_paths.csv"))

  defined <- as.data.table(parameterEstimates(fit_boot, ci = TRUE, boot.ci.type = "bca.simple"))
  defined <- defined[op == ":="]
  defined[, q_bh := p.adjust(pvalue, method = "BH")]
  fwrite(defined, file.path(output_dir, "bootstrap_indirect_effects.csv"))

  invisible(list(fit_mlr = fit_mlr, fit_boot = fit_boot))
}

if (identical(environment(), globalenv()) && !interactive()) {
  root <- Sys.getenv("PROJECT_ROOT", ".")
  run_sem_model(
    analysis_csv = file.path(root, "data", "sem_analysis_dataset.csv"),
    output_dir = file.path(root, "results", "sem_neutrophil"),
    mediator_col = "neutrophil_count",
    prs_col = "neutrophil_prs",
    brain_cols = c("brain_roi_1", "brain_roi_2"),
    cognition_cols = c("cognitive_score_1", "cognitive_score_2"),
    mental_health_cols = c("mental_health_score_1", "mental_health_score_2"),
    covariates = c("age", "sex", "assessment_center")
  )
}
