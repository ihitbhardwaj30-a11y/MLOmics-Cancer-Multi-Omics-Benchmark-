# Dataset Sources â€” TCGA-BRCA Multi-Omics Benchmark

**Project:** ERBench-BRCA: A Pre-Registered Statistical and Machine Learning Benchmark of Multi-Omics Biomarkers in Breast Cancer
**Cohort:** TCGA-BRCA (Breast Invasive Carcinoma)
**Primary outcome:** ER-positive vs ER-negative classification
**Status:** Preliminary source selection; final files and metadata require verification.

## 1. RNA Expression

- **Proposed source:** NCI Genomic Data Commons (GDC), TCGA-BRCA.
- **Portal:** https://portal.gdc.cancer.gov/projects/TCGA-BRCA
- **Data category:** Transcriptome Profiling.
- **Proposed data:** Harmonized RNA-seq gene expression quantification.
- **Workflow / data type:** Exact workflow and quantification unit must be verified before selection.
- **Sample type:** Primary tumour samples.
- **Genome reference:** Record the reference genome and annotation associated with the selected GDC workflow.
- **File format:** To be verified from the selected files.
- **Download method:** GDC Data Portal or GDC API.
- **Status:** Source identified; exact file selection not yet verified.
### Preliminary Availability Check

- Portal: GDC Data Repository
- Project cohort: TCGA-BRCA
- Data Category: Transcriptome Profiling
- Experimental Strategy: RNA-Seq
- Data Type: Gene Expression Quantification
- Workflow Type: STAR - Counts
- Access: Open
- Files displayed: 1,231
- Cases displayed: 1,095
- Total displayed file size: 5.22 GB
- Verification date: 31 December 2026
- Primary tumour-only patient count: Not yet verified.
- Final eligible RNA patient count: Not yet verified.

**Note:** These are portal result counts, not the final analytical cohort size. Multiple files may belong to one case. Sample-level filtering and patient-level deduplication are still required.

## 2. DNA Alterations

### 2.1 Somatic mutations (SNVs and indels)

- **Proposed source:** TCGA PanCancer Atlas study on cBioPortal.
- **Study:** Breast Invasive Carcinoma (TCGA, PanCancer Atlas).
- **Study page:** https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018
- **Proposed data:** Somatic mutation calls.
- **Sample type:** Primary tumour samples; confirm from sample metadata.
- **Genome build:** Verify the mutation file's annotation before analysis.
- **File format:** To be verified.
- **Status:** Source identified; exact file and genome build not yet verified.

### 2.2 Copy-number alterations (CNAs)

- **Proposed source:** TCGA PanCancer Atlas study on cBioPortal.
- **Proposed data:** GISTIC-derived copy-number alteration calls.
- **Sample type:** Primary tumour samples; confirm from sample metadata.
- **Genome build:** cBioPortal reports hg19 for its segmented copy-number data; verify the selected CNA file separately.
- **File format:** To be verified.
- **Status:** Source identified; exact file and genome build not yet verified.

## 3. Protein Expression

- **Proposed primary source:** TCGA RPPA data from the PanCancer Atlas study.
- **Study page:** https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018
- **Data type:** Reverse Phase Protein Array (RPPA).
- **Sample type:** Tumour samples; verify sample identifiers.
- **File format:** To be verified.
- **Download method:** cBioPortal study download / DataHub.
- **Reason for selection:** RPPA has substantially broader reported sample coverage than the smaller CPTAC mass-spectrometry subset.
- **Status:** Proposed; exact file and preprocessing details not yet verified.

## 4. DNA Methylation

- **Proposed source:** TCGA-BRCA methylation data.
- **Candidate platform:** Illumina HumanMethylation450 (HM450).
- **Portal:** https://portal.gdc.cancer.gov/projects/TCGA-BRCA
- **Alternative study source:** cBioPortal TCGA PanCancer Atlas.
- **Sample type:** Primary tumour samples; verify sample identifiers.
- **File format:** To be verified.
- **Important:** HM27 and HM450 data must not be treated as interchangeable. The selected platform must be consistent across the cohort.
- **Status:** Candidate source identified; platform and exact files not yet verified.

## 5. Clinical Data and ER Status

- **Proposed source:** GDC TCGA-BRCA clinical and biospecimen metadata.
- **Portal:** https://portal.gdc.cancer.gov/projects/TCGA-BRCA
- **Required label:** ER status (positive or negative).
- **Exact clinical field:** Not yet verified.
- **Measurement method:** To be verified (for example, immunohistochemistry).
- **Label encoding:** ER-positive = 1; ER-negative = 0.
- **Missing / equivocal / indeterminate values:** Exclude from the primary binary classification analysis unless a justified alternative is specified in the protocol.
- **Patient/sample matching:** Document how the clinical record is linked to the tumour sample.
- **Status:** Clinical source identified; exact field and label extraction procedure not yet verified.

## 6. Patient Matching and Data Harmonisation

- Use patient-level identifiers for matching across modalities.
- Retain primary tumour samples for the primary analysis.
- Avoid treating multiple samples from one patient as independent observations.
- Record genome builds, platforms, processing pipelines and data versions.
- Do not merge datasets with incompatible identifiers or processing without a documented harmonisation strategy.
- Calculate the actual common-patient intersection across all four modalities and valid ER labels before deciding the final cohort.

## 7. References and Verification

1. GDC TCGA-BRCA project: https://portal.gdc.cancer.gov/projects/TCGA-BRCA
2. GDC API documentation: https://gdc.cancer.gov/developers/gdc-application-programming-interface-api
3. cBioPortal TCGA PanCancer Atlas study: https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018
4. cBioPortal DataHub: https://github.com/cBioPortal/datahub

**Important:** Portal-level sample counts are not equivalent to the final number of eligible patients. Exact files, metadata, clinical label definitions and patient overlap must be independently verified before downloading or modelling.
