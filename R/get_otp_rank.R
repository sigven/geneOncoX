#' @title
#' Get rank of genes according to association to cancer (Open Targets Platform)
#'
#' @description
#' Downloads and returns a dataset that ranks genes according to aggregated 
#' association scores between genes and cancer phenotype terms 
#' from the Open Targets Platform. Only direct, high-confidence
#' target-disease associations (association score >= 0.02, supported by
#' at least two data types) are considered. For each primary tumor site,
#' association scores across cancer phenotypes are summed per gene and
#' converted to a percentile rank (\emph{tissue_assoc_rank}); the
#' tissue-specific ranks are in turn summed across sites and converted to
#' a pan-cancer percentile rank (\emph{global_assoc_rank}).
#'
#' * `metadata` - a data frame with metadata regarding annotation
#'                resources used
#' * `records` - a data frame with gene scores/ranks (one record per gene and primary site)
#' * `associations` - a data frame with the gene-disease associations
#'   underlying the ranks (one record per gene, disease and primary site)
#'
#' @param cache_dir Local directory for data download
#' @param force_download Logical indicating if local cache should be overwritten
#' (set to TRUE to re-download if file exists in cache)
#'
#' @returns
#' \strong{metadata} - A data frame with 10 rows and 6 columns:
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
#' \strong{records} - A data frame with one row per gene and primary site,
#' and the following columns:
#' \itemize{
#'   \item \emph{entrezgene} - NCBI Entrez gene identifier
#'   \item \emph{ensembl_gene_id} - Ensembl gene identifier
#'   \item \emph{primary_site} - Primary tumor site
#'   \item \emph{tissue_assoc_score} - tissue-specific aggregated association score
#'   \item \emph{tissue_assoc_rank} - tissue-specific cancer rank
#'   \item \emph{global_assoc_score} - pan-cancer aggregated association score
#'   \item \emph{global_assoc_rank} - cancer gene rank (pan-cancer, across tissues)
#' }
#'
#' \strong{associations} - A data frame with one row per gene, disease and
#' primary site, and the following columns:
#' \itemize{
#'   \item \emph{entrezgene} - NCBI Entrez gene identifier
#'   \item \emph{ensembl_gene_id} - Ensembl gene identifier
#'   \item \emph{disease_efo_id} - disease identifier (EFO)
#'   \item \emph{direct_ot_association} - direct association (T)
#'   \item \emph{ot_datatype_support} - data types supporting the association
#'   \item \emph{ot_association_score} - Open Targets association score
#'   \item \emph{efo_name} - disease name (EFO)
#'   \item \emph{primary_site} - primary tumor site (NA if not cancer-specific)
#'   \item \emph{cancer_phenotype} - logical, disease is a cancer phenotype
#' }
#'
#' @examples
#' \dontrun{
#' library(geneOncoX)
#' gene_otp_rank <- get_otp_rank(cache_dir = tempdir())
#' }
#'
#' @export
#'

get_otp_rank <- function(cache_dir = NA, force_download = FALSE) {
  dat <- get_gox_data(
    cache_dir = cache_dir,
    force_download = force_download,
    db = "otp_rank"
  )
  return(dat)
}
