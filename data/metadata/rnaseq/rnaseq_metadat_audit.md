# RNA-seq Metadata Audit â€” TCGA-BRCA

**Project:** TCGA-BRCA (Breast Invasive Carcinoma)
**Data source:** Genomic Data Commons (GDC)
**Data category:** Transcriptome Profiling
**Experimental strategy:** RNA-Seq
**Data type:** Gene Expression Quantification
**Workflow:** STAR - Counts
**Access:** Open

## 1. Objective

The objective of this audit was to assess the availability and basic metadata quality of RNA-seq data for the TCGA-BRCA cohort before downloading and processing the actual expression data.

The audit focuses on patient identifiers, sample types, file multiplicity, workflow consistency and overlap with the clinical dataset containing ER status information.

## 2. Metadata Summary

| Metric | Result |
|---|---:|
| Total RNA-seq files | 1,231 |
| Unique GDC cases | 1,095 |
| Unique patients | 1,095 |
| Patients with primary tumour RNA-seq | 1,095 |
| Patients with multiple files across sample types | 124 |
| Patients with multiple primary tumour files | 11 |
| Missing identifiers | 0 |

## 3. Sample Type Distribution

| Sample type | Files | Patients |
|---|---:|---:|
| Primary tumour (01) | 1,111 | 1,095 |
| Solid tissue normal (11) | 113 | 113 |
| Metastatic (06) | 7 | 7 |

Sample type 01 represents primary tumour samples and is the intended sample type for the primary analysis.

## 4. File Multiplicity and Technical Considerations

- 124 patients have multiple RNA-seq files across sample types.
- 11 patients have multiple primary tumour files.
- Five of these 11 patients have two aliquots originating from the same vial.
- A consistent file-selection rule must be established before analysis.
- Workflow-version differences were identified in seven files.
- Primary tumour files include 813 files with 50 bp read length and 298 files with 48 bp read length.

These differences require further investigation before expression matrices are combined.

## 5. Clinical Dataset Overlap

The RNA-seq metadata was compared with the clinical dataset containing ER status.

| Metric | Result |
|---|---:|
| RNA-seq primary tumour patients | 1,095 |
| Patients matched to clinical records | 1,094 |
| RNA-seq patients absent from clinical file | 1 |
| Clinical patients without RNA-seq | 3 |

| RNA-seq patients absent from clinical file | 1 |

Three clinical patients were absent from the RNA-seq metadata.
Individual patient identifiers are retained in the private audit records.

Among the 1,094 matched patients, 807 were ER-positive and 237 were ER-negative.

Therefore, 1,044 patients have both primary tumour RNA-seq availability and a binary ER-status label.

## 6. Preliminary Data Quality Observations

- All metadata records were reported to use the STAR - Counts workflow.
- Seven records have workflow-version differences.
- Read-length variation was observed among primary tumour files.
- Multiple primary tumour files exist for 11 patients.
- Patient identifiers were successfully matched with the clinical dataset, apart from one RNA-seq patient without a corresponding clinical record.

These observations will be considered during subsequent preprocessing and sample-selection decisions.

## 7. Limitations

1. The metadata audit does not establish the biological quality of the RNA-seq expression data.
2. The final file-selection rule for patients with multiple primary tumour files has not yet been established.
3. Workflow-version and read-length compatibility require further assessment.
4. The final analysis cohort has not been locked.
5. The GDC metadata JSON did not independently record the TCGA-BRCA project identifier. The project filter was applied through the GDC portal and requires supporting filter documentation.

## 8. Current Status

**Status: Preliminary metadata audit completed.**

No expression data files have been processed, no patients have been excluded, and no final cohort has been established.

The 1,044 patients with binary ER status and primary tumour RNA-seq availability constitute the current observed overlap, not the final modelling cohort.

## 9. Next Steps

1. Collect metadata and sample sheets for SNV/indel, CNA, RPPA and HM450 methylation.
2. Validate patient identifiers and sample types for each modality.
3. Establish consistent rules for handling multiple files and aliquots.
4. Calculate patient-level overlap across the four omics modalities.
5. Establish final inclusion and exclusion criteria before downloading and preprocessing expression data.

---

**Note:** This document records metadata availability and audit observations only. It does not represent completed RNA-seq preprocessing or biological analysis.
