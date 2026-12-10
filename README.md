&nbsp;

# geneOncoX <a href="https://sigven.github.io/geneOncoX/"><img src="man/figures/logo.png" align="right" height="130" width="113"/></a>

__Which human genes are implicated in tumor development__? 

**geneOncoX** is an R package that address this question through the integration of a number of resources with respect to the functional roles of cancer genes, and also their representation in commercially available targeted sequencing assays (gene panels). The integrated annotations include the following resources:

-   [IntOGen](https://www.intogen.org/download) - compendium of mutational cancer driver genes
-   [Network of Cancer Genes](http://ncg.kcl.ac.uk/) - collection of curated cancer genes
-   [CanVar-UK](https://canvaruk.org/) - cancer predisposition genes
-   [CancerMine](http://bionlp.bcgsc.ca/cancermine/) - text-mined predictions of tumor suppressor genes, proto-oncogenes and cancer drivers
-   [DNA repair genes](https://www.mdanderson.org/documents/Labs/Wood-Laboratory/human-dna-repair-genes.html) - collection of genes involved in DNA repair
-   [Genomics England PanelApp](https://panelapp.genomicsengland.co.uk/) - collections of cancer gene panels used in clinical diagnostics
-   [TSO500 targets](https://emea.illumina.com/products/by-brand/trusight-oncology/tso-500-portfolio.html) - cancer genes targeted by Illumina's TSO500 gene panel
-   [F1CDx targets](https://www.foundationmedicine.com/test/foundationone-cdx) - cancer genes targeted by Foundation One's F1CDx gene panel
-   [DepMap](https://depmap.org/portal/) - gene essentiality/dependency from genome-wide CRISPR screens in cancer cell lines (via [Open Targets Platform](https://platform.opentargets.org/))
-   [Open Targets Platform](https://platform.opentargets.org/) - target-disease associations, used to rank genes according to their relevance for cancer (tissue-specific and pan-cancer)
-   [ClinGen](https://clinicalgenome.org/) - gene-disease validity curations and dosage sensitivity (haploinsufficiency/triplosensitivity) of cancer predisposition genes
-   [GenCC](https://thegencc.org/) - gene-disease validity curations aggregated across curation groups (ClinGen, Orphanet, PanelApp, G2P, diagnostic laboratories) for cancer predisposition genes

The package offers a few pre-processed datasets, along with metadata, that the user can retrieve and use for their own projects or set-ups. The package utilizes the [googledrive](https://googledrive.tidyverse.org/) R package to download the pre-processed and documented datasets to a local cache directory provided by the user.

### Installation

`remotes::install_github('sigven/geneOncoX')`

### Usage

The package offers (currently) six different functions, that each retrieves a specific dataset that can be of use for gene annotation purposes.

-   [`get_basic()`](https://sigven.github.io/geneOncoX/reference/get_basic.html) - retrieves basic, non-transcript-specific gene annotations. Includes tumor suppressor gene/oncogene/driver annotations from multiple resources, NCBI gene summary descriptions, as well as multiple predictions/scores when it comes to gene indispensability and loss-of-function tolerance, and gene essentiality in cancer cell lines (DepMap)

-   [`get_gencode()`](https://sigven.github.io/geneOncoX/reference/get_gencode.html) - retrieves two datasets ( *grch37* and *grch38* ) with human gene transcripts from GENCODE, including cross-references to RefSeq, [UniProt](https://www.uniprot.org), [APPRIS](https://appris.bioinfo.cnio.es/#/), and [MANE](https://www.ncbi.nlm.nih.gov/refseq/MANE/)

-   [`get_alias()`](https://sigven.github.io/geneOncoX/reference/get_alias.html) - retrieves a list of gene synonyms, indicating which synonyms are ambiguous or nonambiguous (with respect to primary gene symbols)

-   [`get_predisposition()`](https://sigven.github.io/geneOncoX/reference/get_predisposition.html) - retrieves a list of genes of relevance for cancer predisposition, utilizing multiple resources, including CanVar-UK, Genomics England PanelApp, [TCGA's PanCancer study](https://pubmed.ncbi.nlm.nih.gov/29625052/), and manually contributed entries. Genes are annotated with ClinGen gene-disease validity and dosage sensitivity curations, and with gene-disease validity curations aggregated by GenCC.

-   [`get_panels()`](https://sigven.github.io/geneOncoX/reference/get_panels.html) - retrieves a collection of \> 40 different panels for various cancer conditions, as found in the Genomics England PanelApp.

-   [`get_otp_rank()`](https://sigven.github.io/geneOncoX/reference/get_otp_rank.html) - retrieves a ranking of genes according to their relevance for cancer (per primary tumor site and pan-cancer), based on aggregated target-disease associations from the Open Targets Platform, along with the underlying gene-disease associations

Technically, each dataset comes as a `list` object in R with

-   a `metadata` data frame that lists URLs, citations, and versions of underlying resources
-   a `records` data frame that contains the actual gene/transcript annotations

### IMPORTANT NOTE

If you use the datasets provided with **geneOncoX**, make sure you properly cite the original publications of the resources integrated, and that you comply with the licensing terms:

1.  IntOGen - [Martínez-Jiménez et al., Nat Rev Cancer, 2020](https://pubmed.ncbi.nlm.nih.gov/32778778/) - [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)
2.  CancerMine - [Lever et al., Nat Methods, 2019](https://pubmed.ncbi.nlm.nih.gov/31110280/) - [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)
3.  Network of Cancer Genes - [Repana et al., Genome Biol, 2019](https://pubmed.ncbi.nlm.nih.gov/30606230/) - *Open Access*
4.  DNA repair genes database - [Woods et al., Science, 2001](https://pubmed.ncbi.nlm.nih.gov/11181991/) - *Open Access*
5.  dbNSFP - [Liu et al., Genome Med, 2020](https://pubmed.ncbi.nlm.nih.gov/33261662/) - *Open Access*
6.  Genomics England PanelApp - [Martin et al., Nat Genet, 2019](https://pubmed.ncbi.nlm.nih.gov/31676867/) - *Commercial use requires separate agreement with GEL, see [licensing terms](https://panelapp.genomicsengland.co.uk/media/files/GEL_-_PanelApp_Terms_of_Use_December_2019.pdf)*
7.  GENCODE - [Frankish et al., Nucleic Acids Res, 2021](https://pubmed.ncbi.nlm.nih.gov/33270111) - *Open Access*
8.  DepMap - [Tsherniak et al., Cell, 2017](https://pubmed.ncbi.nlm.nih.gov/28753430/) - [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
9.  Open Targets Platform - [Ochoa et al., Nucleic Acids Res, 2021](https://pubmed.ncbi.nlm.nih.gov/33196847/) - [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)
10. ClinGen - [Rehm et al., N Engl J Med, 2015](https://pubmed.ncbi.nlm.nih.gov/26014595/) - [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)
11. GenCC - [DiStefano et al., Genet Med, 2022](https://pubmed.ncbi.nlm.nih.gov/35507016/) - [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)

### Contact

sigven AT ifi.uio.no
