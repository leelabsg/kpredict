# QTL colocalization and association analysis scripts

This repository contains publication-ready R scripts for:

1. generating coloc regions from SAIGE QTL summary statistics;
2. running QTL-QTL colocalization, for example pQTL versus targeted metabolite QTL and NMR serum/urine metabolite QTL panels;
3. running QTL-GWAS colocalization, for example QTL versus T2D GWAS;
4. running omics-phenotype, medication-omics, and omics-omics association models.

All local paths and cohort-specific file names are isolated in `config.R`. The tracked `config_template.R` contains placeholders and expected schemas. Do not commit private data, individual-level covariates, summary statistics, PLINK reference files, or result files.

## Setup

```bash
cp config_template.R config.R
# Edit config.R so paths point to your local data and LD reference files.
```

Required R packages:

```r
install.packages(c("data.table"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("GenomicRanges", "IRanges"))
install.packages("coloc")
```

PLINK 1.9 must be available either on `PATH` or through `plink$bin` in `config.R`. The scripts expect chromosome-specific binary reference files such as `chr1.bed`, `chr1.bim`, `chr1.fam`, ..., unless `plink$ref_prefix` is edited.

## Expected input columns

### SAIGE QTL summary statistics

Required for coloc:

| Column | Meaning |
|---|---|
| `MarkerID` | SNP ID used in the PLINK LD reference |
| `CHR` | Chromosome, with or without `chr` prefix |
| `POS` | Base-pair position, same genome build as the LD reference and GWAS |
| `Allele1`, `Allele2` | Alleles used for harmonization |
| `AF_Allele2` | Allele frequency; converted to MAF |
| `BETA`, `SE` | Effect estimate and standard error |
| `N` | Sample size; median N within a region is used by coloc |
| `p.value_gc` | P value used by region generation |

### Coordinate file for cis/trans annotation

Only needed for omics layers with genomic coordinates, typically pQTL proteins. Column names are configured through `qtl_sources[[...]]$coord_cols`. The default template expects:

`Protein`, `Chromosome`, `Start`, `End`

Omics layers without genomic coordinates can use `coord_file = NA_character_`; their `cis_trans` value will be `NA`.

### GWAS summary statistics

The default template expects T2D-like columns:

`Chr_hg38`, `Pos_hg38`, `MarkerName_hg38`, `EA`, `NEA`, `Beta`, `SE`, `P`, `EAF`, `Neff`

Edit `gwas_coloc$gwas$column_map` in `config.R` if your GWAS file uses different column names. For case-control GWAS, set:

```r
gwas_coloc$gwas$type <- "cc"
gwas_coloc$gwas$case_proportion <- cases / (cases + controls)
```

Using a quantitative approximation for case-control GWAS is disabled by default and must be explicitly enabled in the config.

### Association model inputs

Individual-level association scripts expect CSV files with:

- `user_id` as the merge key;
- optional `date` column, which is dropped automatically;
- covariate columns matching the formulas in `config.R`;
- omics columns as numeric values;
- phenotype columns coded as `0/1` for binary outcomes or numeric for continuous outcomes.

Non-syntactic omics names, such as names containing hyphens or spaces, are handled internally through temporary model variables.

## Run order

```bash
Rscript generate_coloc_regions.R --config config.R
Rscript run_coloc.R --config config.R
Rscript run_coloc_gwas.R --config config.R
Rscript run_associations.R --config config.R
Rscript run_asso_drug.R --config config.R
Rscript run_prot_met_asso.R --config config.R
```

For QTL-GWAS coloc, a region subset can be processed with:

```bash
Rscript run_coloc_gwas.R --config config.R --start 1 --end 100
```

## Main outputs

| Script | Main output |
|---|---|
| `generate_coloc_regions.R` | `regions_with_info.csv` |
| `run_coloc.R` | `coloc_combined.tsv`, plus method-specific `coloc_abf_combined.tsv` and `coloc_susie_combined.tsv` |
| `run_coloc_gwas.R` | `coloc_<trait>_combined.tsv`, plus method-specific ABF/SuSiE files and optional diagnostic plots |
| `run_associations.R` | one CSV per omics dataset |
| `run_asso_drug.R` | one CSV per omics dataset |
| `run_prot_met_asso.R` | one CSV per predictor omics feature per panel |

Each script also writes a `sessionInfo_*.txt` file to its output directory for reproducibility.

## Notes for manuscript/GitHub release

- Keep `config_template.R` tracked; keep local `config.R` ignored.
- Do not commit PLINK reference files, individual-level covariates, raw omics matrices, GWAS/QTL summary statistics, or generated results unless they are explicitly approved for public release.
- Record genome build consistency across QTL, GWAS, and LD reference inputs.
- For pQTL versus mQTL coloc, LD is computed from anchor-region SNPs, and comparison panels are harmonized to the anchor SNP IDs/alleles.
- Palindromic SNPs are dropped by default (`drop_palindromic = TRUE`) to reduce allele-orientation ambiguity. Change this only if allele-frequency-based harmonization is added.
