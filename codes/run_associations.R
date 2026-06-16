#!/usr/bin/env Rscript
# =============================================================================
# run_associations.R
#
# Omics -> phenotype/disease associations across multiple omics datasets.
# Binary outcomes use logistic regression; continuous outcomes use linear models.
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
assoc_cfg <- cfg_get(cfg, "phenotype_association", required = TRUE)
cov_sets <- cfg_get(cfg, "cov_sets", required = TRUE)

outdir <- assoc_cfg$outdir %||% file.path("results", "associations_phenotype")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

min_case <- assoc_cfg$min_case %||% 50
min_n <- assoc_cfg$min_n %||% 100
non_outcome_cols <- assoc_cfg$non_outcome_cols %||% c("sex", "hospital_id", "age", "BMI", "eGFR")
datasets <- assoc_cfg$datasets
if (is.null(datasets) || length(datasets) == 0) stop("phenotype_association$datasets is empty.")

profile_outcomes <- function(disease_dt) {
  cols <- setdiff(names(disease_dt), c("user_id", "date"))
  res <- lapply(cols, function(x) {
    fam <- classify_outcome(disease_dt[[x]])
    vals <- suppressWarnings(as.numeric(disease_dt[[x]]))
    signal <- if (fam == "binary") sum(vals == 1, na.rm = TRUE) else sum(!is.na(vals))
    list(family = fam, signal = signal)
  })
  names(res) <- cols
  res
}

profiles <- lapply(datasets, function(ds) {
  dt <- fread(ds$disease_file)
  dt <- drop_optional_date(dt)
  profile_outcomes(dt)
})

common_outcomes <- Reduce(intersect, lapply(profiles, names))
common_outcomes <- setdiff(common_outcomes, non_outcome_cols)
valid_outcomes <- common_outcomes[
  vapply(common_outcomes, function(oc) {
    all(vapply(profiles, function(p) {
      info <- p[[oc]]
      if (info$family == "binary") info$signal >= min_case else info$signal >= min_n
    }, logical(1)))
  }, logical(1))
]

message("Valid outcomes shared across all datasets: ", length(valid_outcomes))
if (length(valid_outcomes) > 0) message("Outcomes: ", paste(valid_outcomes, collapse = ", "))
if (length(valid_outcomes) == 0) stop("No outcomes meet thresholds across all datasets.")

run_models <- function(ds, outcomes_to_use) {
  covs <- drop_optional_date(fread(ds$cov_file))
  omics_dt <- drop_optional_date(fread(ds$omics_file))
  disease_dt <- drop_optional_date(fread(ds$disease_file))

  require_columns(covs, "user_id", context = ds$cov_file)
  require_columns(omics_dt, "user_id", context = ds$omics_file)
  require_columns(disease_dt, "user_id", context = ds$disease_file)

  outcomes <- intersect(outcomes_to_use, names(disease_dt))
  if (length(outcomes) == 0) {
    warning("No valid outcomes in ", ds$disease_file)
    return(NULL)
  }

  duplicate_outcome_cols <- intersect(names(covs), outcomes)
  if (length(duplicate_outcome_cols) > 0) covs <- covs[, !duplicate_outcome_cols, with = FALSE]

  dt <- merge(covs, omics_dt, by = "user_id")
  dt <- merge(dt, disease_dt[, c("user_id", outcomes), with = FALSE], by = "user_id")

  omics_cols <- setdiff(names(omics_dt), "user_id")
  cov_list <- cov_sets[[ds$cov_set]]
  if (is.null(cov_list)) stop("Unknown cov_set for dataset ", ds$name, ": ", ds$cov_set)

  all_results <- list()
  for (omics in omics_cols) {
    for (outcome in outcomes) {
      family_type <- classify_outcome(dt[[outcome]])
      model_family <- if (family_type == "binary") stats::binomial() else stats::gaussian()

      for (model_name in names(cov_list)) {
        cov_formula <- cov_list[[model_name]]
        cov_vars <- all.vars(stats::as.formula(paste("~", cov_formula)))
        if (outcome %in% cov_vars) next

        vars_needed <- unique(c("user_id", omics, outcome, cov_vars))
        if (!all(vars_needed %in% names(dt))) next

        dt2 <- na.omit(dt[, ..vars_needed])
        if (nrow(dt2) == 0) next
        dt2[, .omics_x := suppressWarnings(as.numeric(get(omics)))]
        dt2[, .outcome_y := suppressWarnings(as.numeric(get(outcome)))]
        dt2 <- dt2[!is.na(.omics_x) & !is.na(.outcome_y)]
        if (nrow(dt2) == 0) next

        if (family_type == "binary") {
          dt2 <- dt2[.outcome_y %in% c(0, 1)]
          res_case <- sum(dt2$.outcome_y == 1, na.rm = TRUE)
          res_control <- sum(dt2$.outcome_y == 0, na.rm = TRUE)
          if (res_case < min_case || res_control == 0) next
        } else {
          if (nrow(dt2) < min_n) next
          res_case <- NA_integer_
          res_control <- NA_integer_
        }

        formula_str <- paste(".outcome_y ~ .omics_x +", cov_formula)
        model <- tryCatch(
          stats::glm(stats::as.formula(formula_str), data = dt2, family = model_family),
          error = function(e) {
            message("Model failed: ", ds$name, " | ", omics, " | ", outcome, " | ", model_name, " -- ", e$message)
            NULL
          }
        )
        if (is.null(model)) next

        coef_dt <- as.data.table(as.data.frame(summary(model)$coefficients), keep.rownames = "index")
        coef_dt <- coef_dt[index == ".omics_x"]
        if (nrow(coef_dt) == 0) next
        p_col <- grep("^Pr\\(", names(coef_dt), value = TRUE)[1]
        if (!is.na(p_col)) coef_dt[, P := get(p_col)]

        coef_dt[, `:=`(
          dataset = ds$name,
          nrow = nrow(dt2),
          res_case = res_case,
          res_control = res_control,
          omics = omics,
          outcome = outcome,
          model = model_name,
          family = family_type,
          formula = formula_str
        )]
        all_results[[length(all_results) + 1L]] <- coef_dt
      }
    }
  }

  if (length(all_results) == 0) {
    warning("No results for ", ds$name)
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
  run_models(ds, valid_outcomes)
}

write_session_info(outdir, "sessionInfo_run_associations.txt")
message("Done.")
