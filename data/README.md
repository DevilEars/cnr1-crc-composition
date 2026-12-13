# Data

Nothing under `data/raw/` or `data/processed/` is committed. `make fetch` downloads the
raw files and records each one in `data/raw/MANIFEST.json` (source URL, retrieval time,
size, SHA-256); `make prepare` builds `data/processed/`.

| Source | What | Access | Terms |
|---|---|---|---|
| NCBI GEO [GSE44076](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE44076) | Affymetrix HG-U219 arrays: 98 colon tumours with paired adjacent normal tissue, 50 healthy mucosa biopsies (PMID 25215506) | SOFT family file from NCBI's file server | [NCBI policies](https://www.ncbi.nlm.nih.gov/home/about/policies/) |
| NCBI GEO [GSE44861](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE44861) | Affymetrix HT HG-U133A arrays (GPL3921): 111 colon tumours and adjacent non-tumour tissues (PMID 23982929). Replication cohort | SOFT family file from NCBI's file server | [NCBI policies](https://www.ncbi.nlm.nih.gov/home/about/policies/) |
| NCBI GEO [GSE104836](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104836) | RNA-seq (GPL21290): 10 colorectal tumours with paired adjacent normal tissue; gene-level TPM table `GSE104836_gene_exp.txt.gz` (PMID 30039525). Replication cohort | Series supplementary file from NCBI's file server | [NCBI policies](https://www.ncbi.nlm.nih.gov/home/about/policies/) |
| cBioPortal `coadread_tcga_pan_can_atlas_2018` | TCGA colorectal PanCancer Atlas: RSEM expression, molecular subtype, stage, survival (TCGA, Cell 2018; PMID 29625048) | cBioPortal REST API | [ODbL 1.0](https://www.cbioportal.org/) unless a study states otherwise |

Public data can change after download (cBioPortal re-imports studies; GEO files are
revised). The manifest records exactly what an analysis used. Rerunning `make fetch`
after deleting `data/raw/` fetches the current versions, which may differ.
