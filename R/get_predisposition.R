#' @title
#' Get human cancer predisposition genes
#'
#' @description
#' Downloads and retrieves a pre-processed dataset of human cancer
#' predisposition genes (CPGs). Genes deemed relevant for cancer predisposition
#' have been collected from multiple resources:
#'
#' * \href{https://panelapp.genomicsengland.co.uk/}{Genomics England PanelApp}
#' * \href{https://pubmed.ncbi.nlm.nih.gov/29625052/}{TCGA's PanCancer study}
#' * \href{https://canvaruk.org/}{CanVar-UK}
#' * Other/manually curated
#'
#' The dataset comes as a `list` object, with two elements:
#'
#' * `metadata` - a data frame with metadata regarding annotation
#'                resources used
#' * `records` - a list with records of cancer predisposing gene,
#'               one record per gene
#'
#' @details
#' \strong{NOTE}: The dataset also contains genes recommended for reporting of
#' incidental findings (ACMG_SF).
#'
#' @param cache_dir Local directory for data download
#' @param force_download Logical indicating if local cache should be overwritten
#'
#' @returns
#' \strong{metadata} - A data frame with 1 row and 6 columns:
#' \itemize{
#'   \item \emph{source} - gene annotation source
#'   \item \emph{annotation_data} - type of annotations used
#'   \item \emph{url} - URL of annotation resource
#'   \item \emph{citation} - publication to cite for annotation source
#'   (citation; PMID)
#'   \item \emph{version} - version used
#'   \item \emph{abbreviation} - abbreviation used in column names of records
#'  }
#'
#' \strong{records} - A data frame with one row per gene, and the
#' following columns:
#' \itemize{
#'   \item \emph{symbol} - official gene symbol
#'   \item \emph{entrezgene} - Entrez gene identifier
#'   \item \emph{gene_biotype} - gene biotype
#'   \item \emph{cpg_moi} - mechanism of inheritance (AD, AR)
#'   \item \emph{cpg_syndrome_cui} - Concept unique identifiers
#'   (CUI, UMLS) - inherited cancer syndromes
#'   \item \emph{cpg_cancer_cui} - Concept unique identifiers (CUI, UMLS) -
#'   inherited cancer conditions
#'   \item \emph{cpg_source} - Sources supporting predisposition gene
#'   PANEL_APP, CANVAR-UK, TCGA_PANCAN_2018, OTHER, ACMG_SF
#'   \item \emph{cpg_phenotypes} - associated cancer phenotypes
#'   \item \emph{cpg_mod} - mechanism of disease)
#'   \item \emph{clingen_validity_curations} - all ClinGen gene-disease
#'   validity curations for the gene, entries separated by ';', each given as
#'   'classification|moi|disease_id_mondo|disease_label'
#'   \item \emph{clingen_validity_best} - highest ClinGen gene-disease
#'   validity classification across all curated diseases (Definitive, Strong,
#'   Moderate, Limited, Disputed, Refuted, No Known Disease Relationship)
#'   \item \emph{clingen_validity_best_cancer} - highest ClinGen gene-disease
#'   validity classification across cancer-related diseases
#'   \item \emph{clingen_hi_score} - ClinGen haploinsufficiency score
#'   (0: no evidence, 1: little evidence, 2: some evidence, 3: sufficient
#'   evidence, 30: autosomal recessive, 40: dosage sensitivity unlikely)
#'   \item \emph{clingen_ts_score} - ClinGen triplosensitivity score
#'   (same scale as clingen_hi_score)
#'   \item \emph{gencc_curations} - all GenCC gene-disease validity curations
#'   for the gene, one entry per disease and mode of inheritance, entries
#'   separated by ';', each given as
#'   'best_classification|moi|disease_curie|disease_title|submitter:classification,...'
#'   \item \emph{gencc_best} - highest GenCC classification across all
#'   curated diseases (Definitive, Strong, Moderate, Supportive, Limited,
#'   Disputed Evidence, Refuted Evidence, No Known Disease Relationship).
#'   'Supportive' is used by Orphanet only, and is not graded on the same
#'   evidence scale as the other classifications
#'   \item \emph{gencc_best_cancer} - highest GenCC classification across
#'   cancer-related diseases
#'   \item \emph{gencc_moi_cancer} - modes of inheritance for cancer-related
#'   diseases classified Supportive or higher (AD, AR, XL, XLR, SD, MT,
#'   UNK: unknown)
#'   \item \emph{gencc_n_submitters_cancer} - number of GenCC submitters
#'   classifying a cancer-related disease as Definitive, Strong or Moderate
#'   \item \emph{gencc_conflict_cancer} - logical, a cancer-related disease
#'   is classified both Definitive/Strong/Moderate and Disputed/Refuted by
#'   different submitters (NA if no cancer-related curations)
#' }
#'
#' @examples
#' \dontrun{
#' library(geneOncoX)
#' gene_predisp <- get_predisposition(cache_dir = tempdir())
#' }
#'
#' @export
#'

get_predisposition <- function(cache_dir = NA, force_download = FALSE) {
  dat <- get_gox_data(
    cache_dir = cache_dir,
    force_download = force_download,
    db = "predisposition"
  )
  return(dat)
}
