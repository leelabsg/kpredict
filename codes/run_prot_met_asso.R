#!/usr/bin/env Rscript
# =============================================================================
# run_prot_met_asso.R
#
# Omics-x predictor -> omics-y outcome associations.
# Default use case: protein predictors and metabolite outcomes.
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
omics_cfg <- cfg_get(cfg, "omics_omics_association", required = TRUE)

covariates <- omics_cfg$covariates %||% "age + as.factor(sex) + BMI + eGFR"
panels <- omics_cfg$panels
if (is.null(panels) || length(panels) == 0) stop("omics_omics_association$panels is empty.")

run_panel <- function(panel) {
  covs <- drop_optional_date(fread(panel$cov_file))
  xo <- drop_optional_date(fread(panel$x_file))
  yo <- drop_optional_date(fread(panel$y_file))

  require_columns(covs, "user_id", context = panel$cov_file)
  require_columns(xo, "user_id", context = panel$x_file)
  require_columns(yo, "user_id", context = panel$y_file)

  xo <- preprocess_omics_table(xo, data_type = panel$x_type %||% "protein", id_col = "user_id")
  yo <- preprocess_omics_table(yo, data_type = panel$y_type %||% "metabolite", id_col = "user_id")

  x_cols <- setdiff(names(xo), "user_id")
  y_cols <- setdiff(names(yo), "user_id")
  x_internal <- paste0(".x_", seq_along(x_cols))
  y_internal <- paste0(".y_", seq_along(y_cols))
  x_map <- data.table(original = x_cols, internal = x_internal)
  y_map <- data.table(original = y_cols, internal = y_internal)

  setnames(xo, x_cols, x_internal)
  setnames(yo, y_cols, y_internal)

  dt <- merge(covs, xo, by = "user_id")
  dt <- merge(dt, yo, by = "user_id")

  cov_vars <- all.vars(stats::as.formula(paste("~", covariates)))
  missing_covs <- setdiff(cov_vars, names(dt))
  if (length(missing_covs) > 0) {
    stop("Panel ", panel$name, " is missing covariate column(s): ", paste(missing_covs, collapse = ", "))
  }

  out_dir <- panel$out_dir %||% file.path("results", "associations_omics_omics", panel$name)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  for (xi in seq_len(nrow(x_map))) {
    predictor <- x_map$original[xi]
    predictor_internal <- x_map$internal[xi]
    results <- list()

    for (yi in seq_len(nrow(y_map))) {
      outcome <- y_map$original[yi]
      outcome_internal <- y_map$internal[yi]
      vars_needed <- unique(c(predictor_internal, outcome_internal, cov_vars))
      if (!all(vars_needed %in% names(dt))) next

      dt2 <- na.omit(dt[, ..vars_needed])
      if (nrow(dt2) == 0) next
      dt2[, .x_pred := suppressWarnings(as.numeric(get(predictor_internal)))]
      dt2[, .y_out := suppressWarnings(as.numeric(get(outcome_internal)))]
      dt2 <- dt2[!is.na(.x_pred) & !is.na(.y_out)]
      if (nrow(dt2) == 0) next

      formula_str <- paste(".y_out ~ .x_pred +", covariates)
      model <- tryCatch(
        stats::lm(stats::as.formula(formula_str), data = dt2),
        error = function(e) {
          message("Model failed: ", panel$name, " | ", predictor, " -> ", outcome, " -- ", e$message)
          NULL
        }
      )
      if (is.null(model)) next

      coef_dt <- as.data.table(as.data.frame(summary(model)$coefficients), keep.rownames = "index")
      coef_dt <- coef_dt[index == ".x_pred"]
      if (nrow(coef_dt) == 0) next
      p_col <- grep("^Pr\\(", names(coef_dt), value = TRUE)[1]
      if (!is.na(p_col)) coef_dt[, P := get(p_col)]

      coef_dt[, `:=`(
        panel = panel$name,
        nrow = nrow(dt2),
        omics = predictor,
        predictor = predictor,
        outcome = outcome,
        model = "full",
        family = "gaussian",
        formula = formula_str
      )]
      results[[length(results) + 1L]] <- coef_dt
    }

    if (length(results) == 0) next
    final_res <- rbindlist(results, use.names = TRUE, fill = TRUE)
    if ("P" %in% names(final_res)) {
      final_res[, BF_Q := stats::p.adjust(P, method = "bonferroni")]
      final_res[, FDR_Q := stats::p.adjust(P, method = "BH")]
    }
    out_file <- file.path(out_dir, paste0(sanitize_filename(predictor), ".csv"))
    fwrite(final_res, out_file)
  }

  write_session_info(out_dir, paste0("sessionInfo_", sanitize_filename(panel$name), ".txt"))
  message("[DONE] Panel ", panel$name, " output directory: ", out_dir)
}

for (panel in panels) {
  message("\n##### Panel: ", panel$name, " #####")
  run_panel(panel)
}

message("Done.")
