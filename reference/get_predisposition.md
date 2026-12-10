# Get human cancer predisposition genes

Downloads and retrieves a pre-processed dataset of human cancer
predisposition genes (CPGs). Genes deemed relevant for cancer
predisposition have been collected from multiple resources:

- [Genomics England PanelApp](https://panelapp.genomicsengland.co.uk/)

- [TCGA's PanCancer study](https://pubmed.ncbi.nlm.nih.gov/29625052/)

- [CanVar-UK](https://canvaruk.org/)

- Other/manually curated

The dataset comes as a `list` object, with two elements:

- `metadata` - a data frame with metadata regarding annotation resources
  used

- `records` - a list with records of cancer predisposing gene, one
  record per gene

## Usage

``` r
get_predisposition(cache_dir = NA, force_download = FALSE)
```

## Arguments

- cache_dir:

  Local directory for data download

- force_download:

  Logical indicating if local cache should be overwritten

## Value

**metadata** - A data frame with 1 row and 6 columns:

- *source* - gene annotation source

- *annotation_data* - type of annotations used

- *url* - URL of annotation resource

- *citation* - publication to cite for annotation source (citation;
  PMID)

- *version* - version used

- *abbreviation* - abbreviation used in column names of records

**records** - A data frame with one row per gene, and the following
columns:

- *symbol* - official gene symbol

- *entrezgene* - Entrez gene identifier

- *gene_biotype* - gene biotype

- *cpg_moi* - mechanism of inheritance (AD, AR)

- *cpg_syndrome_cui* - Concept unique identifiers (CUI, UMLS) -
  inherited cancer syndromes

- *cpg_cancer_cui* - Concept unique identifiers (CUI, UMLS) - inherited
  cancer conditions

- *cpg_source* - Sources supporting predisposition gene PANEL_APP,
  CANVAR-UK, TCGA_PANCAN_2018, OTHER, ACMG_SF

- *cpg_phenotypes* - associated cancer phenotypes

- *cpg_mod* - mechanism of disease)

- *clingen_validity_curations* - all ClinGen gene-disease validity
  curations for the gene, entries separated by ';', each given as
  'classification\|moi\|disease_id_mondo\|disease_label'

- *clingen_validity_best* - highest ClinGen gene-disease validity
  classification across all curated diseases (Definitive, Strong,
  Moderate, Limited, Disputed, Refuted, No Known Disease Relationship)

- *clingen_validity_best_cancer* - highest ClinGen gene-disease validity
  classification across cancer-related diseases

- *clingen_hi_score* - ClinGen haploinsufficiency score (0: no evidence,
  1: little evidence, 2: some evidence, 3: sufficient evidence, 30:
  autosomal recessive, 40: dosage sensitivity unlikely)

- *clingen_ts_score* - ClinGen triplosensitivity score (same scale as
  clingen_hi_score)

- *gencc_curations* - all GenCC gene-disease validity curations for the
  gene, one entry per disease and mode of inheritance, entries separated
  by ';', each given as
  'best_classification\|moi\|disease_curie\|disease_title\|submitter:classification,...'

- *gencc_best* - highest GenCC classification across all curated
  diseases (Definitive, Strong, Moderate, Supportive, Limited, Disputed
  Evidence, Refuted Evidence, No Known Disease Relationship).
  'Supportive' is used by Orphanet only, and is not graded on the same
  evidence scale as the other classifications

- *gencc_best_cancer* - highest GenCC classification across
  cancer-related diseases

- *gencc_moi_cancer* - modes of inheritance for cancer-related diseases
  classified Supportive or higher (AD, AR, XL, XLR, SD, MT, UNK:
  unknown)

- *gencc_n_submitters_cancer* - number of GenCC submitters classifying a
  cancer-related disease as Definitive, Strong or Moderate

- *gencc_conflict_cancer* - logical, a cancer-related disease is
  classified both Definitive/Strong/Moderate and Disputed/Refuted by
  different submitters (NA if no cancer-related curations)

## Details

**NOTE**: The dataset also contains genes recommended for reporting of
incidental findings (ACMG_SF).

## Examples

``` r
if (FALSE) { # \dontrun{
library(geneOncoX)
gene_predisp <- get_predisposition(cache_dir = tempdir())
} # }
```
