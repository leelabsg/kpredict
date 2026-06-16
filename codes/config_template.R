# =============================================================================
# config_template.R
# Copy this file to config.R and edit paths before running the analysis scripts.
# Keep config.R out of Git if it contains private/local paths.
# =============================================================================

# Project-level directories ----------------------------------------------------
project_dir <- Sys.getenv("PROJECT_DIR", unset = getwd())
input_dir   <- file.path(project_dir, "data")
output_dir  <- file.path(project_dir, "results")

# Shared PLINK/LD settings -----------------------------------------------------
plink <- list(
  bin        = Sys.getenv("PLINK_BIN", unset = "plink"),
  ref_dir    = file.path(input_dir, "ld_reference"),
  ref_prefix = "chr",          # expects chr1.bed/bim/fam, chr2.bed/bim/fam, ...
  threads    = 1,
  keep_temp_ld_files = FALSE
)

# QTL summary-statistic sources ------------------------------------------------
# Required SAIGE columns for coloc: MarkerID, CHR, POS, Allele1, Allele2,
# AF_Allele2, BETA, SE, N. Region generation additionally uses p.value_gc.
qtl_sources <- list(
  pQTL = list(
    base_dir     = file.path(input_dir, "SAIGE_pQTL_MAFge0.01"),
    file_pattern = "(_0)?_step2_all\\.MAFge0\\.01\\.txt\\.gz$",
    id_strip     = "(_0)?_step2_all\\.MAFge0\\.01\\.txt\\.gz$",
    coord_file   = file.path(input_dir, "protein_to_gene_coordinates.tsv"),
    coord_cols   = c(id = "Protein", chr = "Chromosome", start = "Start", end = "End")
  ),
  mQTL = list(
    base_dir     = file.path(input_dir, "SAIGE_mQTL_MAFge0.01"),
    file_pattern = "(_0)?_step2_all\\.MAFge0\\.01\\.txt\\.gz$",
    id_strip     = "(_0)?_step2_all\\.MAFge0\\.01\\.txt\\.gz$",
    coord_file   = NA_character_,
    coord_cols   = NULL
  ),
  mQTL_NMR_serum = list(
    base_dir     = file.path(input_dir, "SAIGE_mQTL_NMR_serum_MAFge0.01"),
    file_pattern = "(_0)?_step2_all\\.MAFge0\\.01\\.txt\\.gz$",
    id_strip     = "(_0)?_step2_all\\.MAFge0\\.01\\.txt\\.gz$",
    coord_file   = NA_character_,
    coord_cols   = NULL
  ),
  mQTL_NMR_urine = list(
    base_dir     = file.path(input_dir, "SAIGE_mQTL_NMR_urine_MAFge0.01"),
    file_pattern = "(_0)?_step2_all\\.MAFge0\\.01\\.txt\\.gz$",
    id_strip     = "(_0)?_step2_all\\.MAFge0\\.01\\.txt\\.gz$",
    coord_file   = NA_character_,
    coord_cols   = NULL
  )
)

# 01_generate_coloc_regions.R -------------------------------------------------
region_generation <- list(
  p_threshold       = 5e-8,
  distance_for_lead = 500000,
  flanking_window   = 500000,
  out_file          = file.path(output_dir, "regions_with_info.csv")
)

# 02_run_coloc.R: pQTL versus metabolite QTL panels ---------------------------
omics_coloc <- list(
  regions_file        = region_generation$out_file,
  anchor_omics_type   = "pQTL",
  compare_omics_types = c("mQTL", "mQTL_NMR_serum", "mQTL_NMR_urine"),
  anchor_filter       = NULL,     # optional character vector of pQTL IDs
  compare_filter_ids  = NULL,     # optional character vector or CSV path with omics/metabolite/id column
  outdir              = file.path(output_dir, "coloc_pqtl_vs_mqtl"),
  min_snps            = 5,
  drop_palindromic    = TRUE,
  write_per_region    = FALSE
)

# 03_run_coloc_gwas.R: QTL versus external GWAS -------------------------------
gwas_coloc <- list(
  regions_file       = region_generation$out_file,
  omics_types_to_run = c("pQTL", "mQTL", "mQTL_NMR_serum", "mQTL_NMR_urine"),
  outdir             = file.path(output_dir, "coloc_qtl_vs_gwas"),
  min_snps           = 5,
  drop_palindromic   = TRUE,
  start_idx          = NULL,
  end_idx            = NULL,
  make_plots         = TRUE,
  gwas = list(
    trait = "T2D",
    file  = file.path(input_dir, "gwas", "T2D_summary_statistics_hg38.txt.gz"),
    type  = "cc",       # use "cc" for case-control traits; use "quant" for continuous traits
    case_proportion = NA_real_,  # required when type == "cc"; cases / (cases + controls)
    allow_quant_approximation_if_s_missing = FALSE,
    column_map = list(
      chr  = "Chr_hg38",
      pos  = "Pos_hg38",
      snp  = "MarkerName_hg38",
      a1   = "EA",
      a2   = "NEA",
      beta = "Beta",
      se   = "SE",
      p    = "P",
      eaf  = "EAF",
      n    = "Neff"
    )
  )
)

# Shared covariate model definitions for association scripts ------------------
cov_sets <- list(
  with_hospital = list(
    baseline = "age + as.factor(sex) + as.factor(hospital_id)",
    eGFR     = "age + as.factor(sex) + as.factor(hospital_id) + eGFR",
    BMI      = "age + as.factor(sex) + as.factor(hospital_id) + BMI",
    full     = "age + as.factor(sex) + as.factor(hospital_id) + BMI + eGFR"
  ),
  no_hospital = list(
    baseline = "age + as.factor(sex)",
    eGFR     = "age + as.factor(sex) + eGFR",
    BMI      = "age + as.factor(sex) + BMI",
    full     = "age + as.factor(sex) + BMI + eGFR"
  )
)

# 04_run_associations.R: omics -> phenotype/disease models --------------------
phenotype_association <- list(
  outdir = file.path(output_dir, "associations_phenotype"),
  min_case = 50,
  min_n = 100,
  non_outcome_cols = c("sex", "hospital_id", "age", "BMI", "eGFR"),
  datasets = list(
    list(name = "protein", cov_file = file.path(input_dir, "covariates", "cov_protein.csv"),
         omics_file = file.path(input_dir, "omics", "proteins.csv"),
         disease_file = file.path(input_dir, "phenotypes", "disease_protein.csv"),
         cov_set = "no_hospital", out_file = file.path(output_dir, "associations_phenotype", "protein.csv")),
    list(name = "metabolite_targeted", cov_file = file.path(input_dir, "covariates", "cov_metabolite_targeted.csv"),
         omics_file = file.path(input_dir, "omics", "metabolites_targeted.csv"),
         disease_file = file.path(input_dir, "phenotypes", "disease_metabolite_targeted.csv"),
         cov_set = "with_hospital", out_file = file.path(output_dir, "associations_phenotype", "metabolite_targeted.csv")),
    list(name = "nmr_serum", cov_file = file.path(input_dir, "covariates", "cov_nmr_serum.csv"),
         omics_file = file.path(input_dir, "omics", "nmr_serum_metabolites.csv"),
         disease_file = file.path(input_dir, "phenotypes", "disease_nmr_serum.csv"),
         cov_set = "with_hospital", out_file = file.path(output_dir, "associations_phenotype", "nmr_serum.csv")),
    list(name = "nmr_urine", cov_file = file.path(input_dir, "covariates", "cov_nmr_urine.csv"),
         omics_file = file.path(input_dir, "omics", "nmr_urine_metabolites.csv"),
         disease_file = file.path(input_dir, "phenotypes", "disease_nmr_urine.csv"),
         cov_set = "no_hospital", out_file = file.path(output_dir, "associations_phenotype", "nmr_urine.csv"))
  )
)

# 05_run_asso_drug.R: medication exposure -> omics models ---------------------
drug_association <- list(
  outdir = file.path(output_dir, "associations_drug"),
  cov_sets = list(
    with_hospital = list(
      baseline = "age + as.factor(sex) + as.factor(hospital_id)",
      full_mde = "age + as.factor(sex) + as.factor(hospital_id) + BMI + eGFR + HbA1c + diabetes_duration"
    ),
    no_hospital = list(
      baseline = "age + as.factor(sex)",
      full_mde = "age + as.factor(sex) + BMI + eGFR + HbA1c + diabetes_duration"
    )
  ),
  exposure_meds = c("SU_eqv_Estimate", "DPP_Estimate", "TZD_Estimate", "SGLT2_Estimate", "GLP1_Estimate"),
  med_covars_all = c("MTF_Estimate", "SU_eqv_Estimate", "DPP_Estimate", "TZD_Estimate", "SGLT2_Estimate",
                     "GLP1_Estimate", "INS", "ACE_Estimate", "ARB_Estimate", "Statin_Intensity"),
  datasets = list(
    list(name = "protein", cov_file = file.path(input_dir, "covariates", "cov_protein.csv"),
         omics_file = file.path(input_dir, "omics", "proteins.csv"),
         data_type = "protein", cov_set = "no_hospital", out_file = file.path(output_dir, "associations_drug", "protein.csv")),
    list(name = "metabolite_targeted", cov_file = file.path(input_dir, "covariates", "cov_metabolite_targeted.csv"),
         omics_file = file.path(input_dir, "omics", "metabolites_targeted.csv"),
         data_type = "metabolite", cov_set = "with_hospital", out_file = file.path(output_dir, "associations_drug", "metabolite_targeted.csv")),
    list(name = "nmr_serum", cov_file = file.path(input_dir, "covariates", "cov_nmr_serum.csv"),
         omics_file = file.path(input_dir, "omics", "nmr_serum_metabolites.csv"),
         data_type = "metabolite", cov_set = "with_hospital", out_file = file.path(output_dir, "associations_drug", "nmr_serum.csv")),
    list(name = "nmr_urine", cov_file = file.path(input_dir, "covariates", "cov_nmr_urine.csv"),
         omics_file = file.path(input_dir, "omics", "nmr_urine_metabolites.csv"),
         data_type = "metabolite", cov_set = "no_hospital", out_file = file.path(output_dir, "associations_drug", "nmr_urine.csv"))
  )
)

# 06_run_prot_met_asso.R: omics-x -> omics-y models ---------------------------
omics_omics_association <- list(
  covariates = "age + as.factor(sex) + BMI + eGFR",
  panels = list(
    list(name = "targeted", cov_file = file.path(input_dir, "covariates", "cov_metabolite_targeted.csv"),
         out_dir = file.path(output_dir, "associations_omics_omics", "targeted"),
         x_file = file.path(input_dir, "omics", "proteins.csv"), x_type = "protein",
         y_file = file.path(input_dir, "omics", "metabolites_targeted.csv"), y_type = "metabolite"),
    list(name = "nmr_serum", cov_file = file.path(input_dir, "covariates", "cov_nmr_serum.csv"),
         out_dir = file.path(output_dir, "associations_omics_omics", "nmr_serum"),
         x_file = file.path(input_dir, "omics", "proteins.csv"), x_type = "protein",
         y_file = file.path(input_dir, "omics", "nmr_serum_metabolites.csv"), y_type = "metabolite"),
    list(name = "nmr_urine", cov_file = file.path(input_dir, "covariates", "cov_nmr_urine.csv"),
         out_dir = file.path(output_dir, "associations_omics_omics", "nmr_urine"),
         x_file = file.path(input_dir, "omics", "proteins.csv"), x_type = "protein",
         y_file = file.path(input_dir, "omics", "nmr_urine_metabolites.csv"), y_type = "metabolite")
  )
)
