## Cancer relevance ranking of genes, based on Open Targets Platform
## target-disease associations (ported from oncoEnrichR data_processing_code)

## Expects (in <raw_db_dir>/opentargets), produced by
## https://github.com/sigven/otp_preprocess:
##  - opentargets_target_<release>.rds
##  - opentargets_association_direct_HC_<release>.rds
## Result is cached as opentargets_assoc_summary_<release>_<score>_<n>.rds
get_opentarget_associations <-
  function(raw_db_dir = "data-raw",
           min_overall_score = 0.02,
           min_num_sources = 2,
           release = NULL,
           update = F){

    stopifnot(!is.null(release))
    rds_fname <- file.path(
      raw_db_dir,
      "opentargets",
      paste0("opentargets_assoc_summary_",
             release, "_", min_overall_score, "_",
             min_num_sources, ".rds"))

    if(update == F & file.exists(rds_fname)){
      ot_associations <- readRDS(file = rds_fname)
      return(ot_associations)
    }

    opentarget_targets <- as.data.frame(
      readRDS(
        file.path(raw_db_dir,
               "opentargets",
               paste0("opentargets_target_",
               release,
               ".rds"))) |>
        dplyr::select(target_ensembl_gene_id,
                      SM_tractability_category,
                      SM_tractability_support,
                      AB_tractability_category,
                      AB_tractability_support) |>
        dplyr::rename(ensembl_gene_id = target_ensembl_gene_id)
      )

    opentarget_associations_raw <- as.data.frame(
      readRDS(
        file.path(raw_db_dir,
                  "opentargets",
                  paste0(
                    "opentargets_association_direct_HC_",
                    release,
                    ".rds"))
      )
    )

    opentarget_datatype_support <- as.data.frame(
      opentarget_associations_raw |>
        dplyr::select(disease_id, target_ensembl_gene_id, datatype_items) |>
        tidyr::separate_rows(datatype_items, sep=",") |>
        tidyr::separate(datatype_items,
                        into = c("datatype","n_evidence","score"),
                        sep="\\|") |>
        dplyr::group_by(disease_id, target_ensembl_gene_id) |>
        dplyr::summarise(datatype_support = paste(
          unique(sort(datatype)), collapse=";"),
          .groups = "drop")
      )

    opentarget_associations_raw <- opentarget_associations_raw |>
      dplyr::left_join(
        opentarget_datatype_support,
        by = c("disease_id", "target_ensembl_gene_id"),
        relationship = "many-to-many")


    opentarget_associations <- as.data.frame(
      opentarget_associations_raw |>
        dplyr::rename(disease_efo_id = disease_id,
                      ensembl_gene_id = target_ensembl_gene_id) |>
        dplyr::mutate(disease_efo_id = stringr::str_replace(
          disease_efo_id,":","_")) |>
        dplyr::filter(association_score >= min_overall_score) |>
        dplyr::filter(stringr::str_count(datatype_items,",") >= min_num_sources - 1) |>
        dplyr::mutate(association_key =
                        paste(disease_efo_id,
                              "T",
                              datatype_support,
                              association_score,
                              sep=":")) |>
        dplyr::group_by(ensembl_gene_id) |>
        dplyr::summarise(
          ot_association = paste(association_key, collapse = "&"),
          .groups = "drop")
    )

    ot_associations <- opentarget_targets |>
      dplyr::left_join(opentarget_associations,
                       by = "ensembl_gene_id",
                       relationship = "many-to-many")

    saveRDS(ot_associations, file = rds_fname)
    return(ot_associations)

  }

quantify_gene_cancer_relevance <- function(
    cache_dir = NA,
    ot_associations = NULL){


  phenotype_auxiliary_maps <- phenOncoX::get_aux_maps(
    cache_dir = cache_dir
  )

  phenotype_cancer_map <- phenOncoX::get_terms(
    cache_dir = cache_dir
  )$records

  umls_concept_map <-
    phenotype_auxiliary_maps$records$umls$concept

  efo_name_map <-
    phenotype_auxiliary_maps$records$efo$efo2name

  phenotype_cancer_efo <-
    umls_concept_map |>
    dplyr::filter(main_term == T) |>
    dplyr::select(cui, cui_name) |>
    dplyr::distinct() |>
    dplyr::inner_join(
      dplyr::select(phenotype_cancer_map,
                    efo_id, cui,
                    cui_name, primary_site),
      by = c("cui", "cui_name"), multiple = "all",
      relationship = "many-to-many") |>
    dplyr::rename(disease_efo_id = efo_id) |>
    dplyr::filter(!is.na(disease_efo_id)) |>
    dplyr::mutate(cancer_phenotype = TRUE) |>
    dplyr::distinct()

  phenotypes_non_primary <- phenotype_cancer_efo |>
    dplyr::filter(is.na(primary_site))

  phenotypes_primary <- phenotype_cancer_efo |>
    dplyr::filter(!is.na(primary_site))

  phenotypes_non_primary <- phenotypes_non_primary |>
    dplyr::anti_join(
      phenotypes_primary, by = c("disease_efo_id","cui")) |>
    dplyr::select(-primary_site)

  ### Hereditary breast/ovarian cancer syndrome
  df <- data.frame(primary_site = 'Breast', cui = 'C0677776', stringsAsFactors = F)
  df <- dplyr::bind_rows(df, data.frame(primary_site = 'Ovary/Fallopian Tube', cui = 'C0677776', stringsAsFactors = F))

  phenotypes_hered_brca_ov <- phenotypes_non_primary |>
    dplyr::left_join(df, by = "cui", multiple = "all",
                     relationship = "many-to-many") |>
    dplyr::filter(!is.na(primary_site))
  ###

  phenotypes_other <- phenotypes_non_primary |>
    dplyr::anti_join(phenotypes_hered_brca_ov, by = "cui") |>
    dplyr::mutate(primary_site = dplyr::case_when(
      stringr::str_detect(tolower(cui_name), "breast") ~ "Breast",
      stringr::str_detect(tolower(cui_name), "meningioma") ~ "CNS/Brain",
      stringr::str_detect(tolower(cui_name), "cancer-predisposing") ~ "Other/Unknown",
      stringr::str_detect(tolower(cui_name), "ovarian|fallopian tube") ~ "Ovary/Fallopian Tube",
      stringr::str_detect(tolower(cui_name), "wilms|papillary renal cell|renal cell carcinoma|renal cell cancer") ~ "Kidney",
      stringr::str_detect(tolower(cui_name), "pancreatic") ~ "Pancreas",
      stringr::str_detect(tolower(cui_name), "lynch|polyposis") ~ "Colon/Rectum",
      stringr::str_detect(tolower(cui_name), "hereditary gastric") ~ "Esophagus/Stomach",
      stringr::str_detect(tolower(cui_name), "prostate") ~ "Prostate",
      stringr::str_detect(tolower(cui_name), "xeroderma|melanoma") ~ "Skin",
      stringr::str_detect(tolower(cui_name), "retinoblastoma") ~ "Eye",
      stringr::str_detect(tolower(cui_name), "medullary thyroid|follicular thyroid|papillary thyroid") ~ "Thyroid",
      TRUE ~ as.character(NA)
    ))


  all_cancer_phenotypes_efo <-
    phenotypes_primary |>
    dplyr::bind_rows(phenotypes_hered_brca_ov) |>
    dplyr::bind_rows(phenotypes_other)

  otdb_tmp <- as.data.frame(
    dplyr::select(ot_associations,
                  ot_association,
                  #symbol,
                  ensembl_gene_id) |>
      dplyr::filter(!is.na(ot_association)) |>
      tidyr::separate_rows(ot_association, sep="&") |>
      tidyr::separate(
        ot_association,
        sep=":",
        c('disease_efo_id',
          'direct_ot_association',
          'ot_datatype_support',
          'ot_association_score')) |>
      dplyr::mutate(ot_association_score =
                      as.numeric(ot_association_score)) |>
      dplyr::filter(!is.na(disease_efo_id)) |>

      dplyr::mutate(
        disease_efo_id = stringr::str_replace(disease_efo_id,"_",":")) |>
      dplyr::left_join(
        dplyr::select(efo_name_map,
                      efo_id, efo_name),
        by = c("disease_efo_id" = "efo_id"),
        multiple = "all",
        relationship = "many-to-many") |>
      ## exclude non-specific cancer associations
      dplyr::filter(
        !stringr::str_detect(
          tolower(efo_name),
          "^(((urogenital|mixed|papillary|hereditary|familial|susceptibility|syndrome|small cell|clear cell|squamous cell|digestive system|endocrine|metastatic|invasive|pharynx|vascular|intestinal|cystic|mucinous|epithelial|benign) )?(neoplasm|carcinoma|adenocarcinoma|cancer))$")
      ) |>
      dplyr::filter(
        !stringr::str_detect(
          tolower(efo_name)," neoplasm$"
        )
      ) |>
      dplyr::left_join(
        dplyr::select(all_cancer_phenotypes_efo,
                      disease_efo_id,
                      primary_site,
                      cancer_phenotype),
        by=c("disease_efo_id"),
        multiple = "all",
        relationship = "many-to-many") |>
      dplyr::mutate(
        cancer_phenotype =
          dplyr::if_else(
            is.na(cancer_phenotype) &
              stringr::str_detect(
                tolower(efo_name),
                "carcinoma|tumor|cancer|neoplasm|melanoma|myeloma|hemangioma|astrocytoma|leiomyoma|leukemia|lymphoma|barrett|glioma|sarcoma|blastoma|teratoma|seminoma"),
            TRUE, as.logical(cancer_phenotype))) |>
      dplyr::mutate(
        cancer_phenotype =
          dplyr::if_else(
            is.na(cancer_phenotype) &
              stringr::str_detect(
                tolower(efo_name),
                "hereditary|familial|susceptibility|syndrome") &
              stringr::str_detect(
                tolower(efo_name),
                "tumor|cancer|lynch|carcinoma|sarcoma|melanoma|blastoma"),
            TRUE, as.logical(cancer_phenotype))) |>
      dplyr::distinct()
  )

  set1 <- otdb_tmp |>
    dplyr::filter(!is.na(primary_site)) |>
    dplyr::distinct()

  set2 <- otdb_tmp |>
    dplyr::filter(is.na(primary_site) & cancer_phenotype == T) |>
    dplyr::select(-c(efo_name, primary_site)) |>
    dplyr::anti_join(
      dplyr::select(set1, disease_efo_id, ensembl_gene_id),
      by = c("disease_efo_id","ensembl_gene_id")) |>
    dplyr::inner_join(
      dplyr::select(efo_name_map,
                    efo_id, efo_name, primary_site),
      by = c("disease_efo_id" = "efo_id"),
      multiple = "all",
      relationship = "many-to-many") |>
    dplyr::distinct() |>
    dplyr::filter(!is.na(primary_site))

  set12 <- dplyr::bind_rows(set1, set2)

  set3 <- otdb_tmp |>
    dplyr::anti_join(
      dplyr::select(set12, disease_efo_id, ensembl_gene_id),
      by = c("disease_efo_id","ensembl_gene_id")) |>
    dplyr::distinct()

  otdb_all <- set12 |>
    dplyr::bind_rows(set3) |>
    dplyr::arrange(primary_site, ensembl_gene_id,
                   dplyr::desc(ot_association_score))

  lgr::lgr$info(paste0(
    "Found n = ", NROW(otdb_all[otdb_all$cancer_phenotype %in% TRUE, ]),
    " gene-cancer associations"))

  otdb_tissue_scores <- as.data.frame(
    otdb_all |>
      dplyr::filter(!is.na(primary_site)) |>
      dplyr::group_by(primary_site, ensembl_gene_id) |>
      dplyr::summarise(
        tissue_assoc_score =
          round(sum(ot_association_score), digits = 6),
        .groups = "drop"
      ) |>
      dplyr::arrange(
        primary_site, dplyr::desc(tissue_assoc_score))
  )

  otdb_site_rank <- data.frame()
  for(s in unique(otdb_tissue_scores$primary_site)){
    tmp <- otdb_tissue_scores |>
      dplyr::filter(primary_site == s) |>
      dplyr::mutate(
        tissue_assoc_rank =
          round(dplyr::percent_rank(tissue_assoc_score),
                digits = 6)
      )
    otdb_site_rank <- otdb_site_rank |>
      dplyr::bind_rows(tmp)
  }

  otdb_global_rank <- as.data.frame(
    otdb_site_rank |>
      dplyr::group_by(.data$ensembl_gene_id) |>
      dplyr::summarise(
        global_assoc_score = sum(
          .data$tissue_assoc_rank),
        .groups = "drop") |>
      dplyr::ungroup() |>
      dplyr::arrange(
        dplyr::desc(.data$global_assoc_score)) |>
      dplyr::mutate(
        global_assoc_rank = round(
          dplyr::percent_rank(.data$global_assoc_score),
          digits = 5))
  )

  otdb <- list()
  ## all (filtered) gene-disease associations, one row per gene,
  ## disease and (optionally) primary site
  otdb$all <- otdb_all
  ## tissue-specific and global (pan-cancer) cancer relevance ranks
  otdb$gene_rank <- otdb_site_rank |>
    dplyr::left_join(
      otdb_global_rank,
      by = "ensembl_gene_id", multiple = "all",
      relationship = "many-to-many")

  return(otdb)

}

## DepMap gene essentiality (CRISPR, Chronos), as summarised per gene in
## opentargets_target_<release>.rds (https://github.com/sigven/otp_preprocess,
## parse_otp_targets_parquet.R). Returns one row per entrezgene; genes not
## screened in DepMap get NA for all columns.
get_depmap_essentiality <- function(
    raw_db_dir = "data-raw",
    release = NULL,
    gene_info = NULL) {

  stopifnot(!is.null(release))
  stopifnot(!is.null(gene_info))
  stopifnot("ensembl_gene_id" %in% colnames(gene_info))

  ot_targets <- readRDS(
    file.path(raw_db_dir, "opentargets",
              paste0("opentargets_target_", release, ".rds")))
  ess_cols <- c("target_is_essential",
                "depmap_n_cell_lines",
                "depmap_n_dependent_cell_lines",
                "depmap_frac_dependent_cell_lines",
                "depmap_mean_gene_effect")
  stopifnot(all(ess_cols %in% colnames(ot_targets)))

  depmap <- as.data.frame(ot_targets) |>
    dplyr::select(ensembl_gene_id = target_ensembl_gene_id,
                  dplyr::all_of(ess_cols)) |>
    dplyr::filter(!is.na(depmap_n_cell_lines) & depmap_n_cell_lines > 0) |>
    dplyr::rename(depmap_common_essential = target_is_essential) |>
    dplyr::mutate(depmap_n_cell_lines = as.integer(depmap_n_cell_lines),
                  depmap_n_dependent_cell_lines =
                    as.integer(depmap_n_dependent_cell_lines)) |>
    dplyr::distinct()
  stopifnot(!any(duplicated(depmap$ensembl_gene_id)))

  depmap <- gene_info |>
    dplyr::filter(!is.na(ensembl_gene_id)) |>
    dplyr::select(entrezgene, ensembl_gene_id) |>
    dplyr::distinct() |>
    dplyr::inner_join(depmap, by = "ensembl_gene_id") |>
    dplyr::select(-ensembl_gene_id) |>
    ## guard against one Entrez gene mapping to several Ensembl ids
    dplyr::group_by(entrezgene) |>
    dplyr::slice_max(depmap_n_cell_lines, n = 1, with_ties = FALSE) |>
    dplyr::ungroup() |>
    as.data.frame()

  lgr::lgr$info(paste0(
    "Parsed DepMap essentiality for n = ", nrow(depmap),
    " genes (n = ", sum(depmap$depmap_common_essential),
    " common essential) - Open Targets ", release))

  return(depmap)
}
