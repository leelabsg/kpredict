#!/usr/bin/env Rscript
# =============================================================================
# run_asso_drug.R
#
# Medication exposure -> omics associations.
# Model: omics ~ medication + covariates (+ other medication covariates).
# =============================================================================

script_dir <- local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = FALSE)) else getwd()
})
source(file.path(script_dir, "utils.R"))
require_packages(c("data.table"))
library(data.table)

cfg <- load_analysis_config(file.path(script_dir, "config_template.R"))
drug_cfg <- cfg_get(cfg, "drug_association", required = TRUE)

outdir <- drug_cfg$outdir %||% file.path("results", "associations_drug")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

cov_sets <- drug_cfg$cov_sets
exposure_meds <- drug_cfg$exposure_meds
med_covars_all <- drug_cfg$med_covars_all %||% character(0)
datasets <- drug_cfg$datasets

if (is.null(cov_sets)) stop("drug_association$cov_sets is missing.")
if (is.null(exposure_meds) || length(exposure_meds) == 0) stop("drug_association$exposure_meds is empty.")
if (is.null(datasets) || length(datasets) == 0) stop("drug_association$datasets is empty.")

run_models <- function(ds) {
  covs <- drop_optional_date(fread(ds$cov_file))
  omics_dt <- drop_optional_date(fread(ds$omics_file))
  require_columns(covs, "user_id", context = ds$cov_file)
  require_columns(omics_dt, "user_id", context = ds$omics_file)

  data_type <- ds$data_type %||% "protein"
  omics_dt <- preprocess_omics_table(omics_dt, data_type = data_type, id_col = "user_id")
  omics_cols <- setdiff(names(omics_dt), "user_id")

  dt <- merge(covs, omics_dt, by = "user_id")
  cov_list <- cov_sets[[ds$cov_set]]
  if (is.null(cov_list)) stop("Unknown cov_set for dataset ", ds$name, ": ", ds$cov_set)

  all_results <- list()
  for (omics in omics_cols) {
    for (exposure in exposure_meds) {
      if (!(exposure %in% names(dt))) next

      for (model_name in names(cov_list)) {
        base_cov_formula <- cov_list[[model_name]]
        if (model_name == "full_mde") {
          med_covars <- setdiff(med_covars_all, exposure)
          med_covars <- med_covars[med_covars %in% names(dt)]
        } else {
          med_covars <- character(0)
        }

        full_cov_formula <- paste(c(base_cov_formula, med_covars), collapse = " + ")
        cov_vars <- all.vars(stats::as.formula(paste("~", full_cov_formula)))
        vars_needed <- unique(c("user_id", omics, exposure, cov_vars))
        if (!all(vars_needed %in% names(dt))) next

        dt2 <- na.omit(dt[, ..vars_needed])
        if (nrow(dt2) == 0) next

        dt2[, .outcome_y := suppressWarnings(as.numeric(get(omics)))]
        dt2[, .exposure_x := to_binary_exposure(get(exposure))]
        for (mc in med_covars) dt2[[mc]] <- to_binary_exposure(dt2[[mc]])
        dt2 <- dt2[!is.na(.outcome_y) & !is.na(.exposure_x)]
        if (nrow(dt2) == 0 || length(unique(dt2$.exposure_x)) < 2) next

        formula_str <- paste(".outcome_y ~ .exposure_x +", full_cov_formula)
        model <- tryCatch(
          stats::lm(stats::as.formula(formula_str), data = dt2),
          error = function(e) {
            message("Model failed: ", ds$name, " | ", omics, " | ", exposure, " | ", model_name, " -- ", e$message)
            NULL
          }
        )
        if (is.null(model)) next

        coef_dt <- as.data.table(as.data.frame(summary(model)$coefficients), keep.rownames = "index")
        coef_dt <- coef_dt[index == ".exposure_x"]
        if (nrow(coef_dt) == 0) next
        p_col <- grep("^Pr\\(", names(coef_dt), value = TRUE)[1]
        if (!is.na(p_col)) coef_dt[, P := get(p_col)]

        coef_dt[, `:=`(
          dataset = ds$name,
          nrow = nrow(dt2),
          omics = omics,
          exposure = exposure,
          outcome = omics,
          model = model_name,
          family = "gaussian",
          data_type = data_type,
          formula = formula_str
        )]
        all_results[[length(all_results) + 1L]] <- coef_dt
      }
    }
  }

  if (length(all_results) == 0) {
    warning("No drug-association results for ", ds$name)
    return(NULL)
  }

  final_res <- rbindlist(all_results, use.names = TRUE, fill = TRUE)
  if ("P" %in% names(final_res)) {
    final_res[, BF_Q := stats::p.adjust(P, method = "bonferroni")]
    final_res[, FDR_Q := stats::p.adjust(P, method = "BH")]
  }

  out_file <- ds$out_file %||% file.path(outdir, paste0(ds$name, ".csv"))
  dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
  fwrite(final_res, out_file)
  message("[DONE] Wrote ", ds$name, ": ", out_file)
  invisible(final_res)
}

for (ds in datasets) {
  message("\n##### Dataset: ", ds$name, " #####")
  run_models(ds)
}

write_session_info(outdir, "sessionInfo_run_asso_drug.txt")
message("Done.")
