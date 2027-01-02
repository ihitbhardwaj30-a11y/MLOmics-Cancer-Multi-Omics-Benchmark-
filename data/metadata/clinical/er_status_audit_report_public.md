# Final ER Status Audit: TCGA-BRCA

## 1. Audit provenance

- **Clinical file:** `nationwidechildrens_org_clinical_patient_brca.txt`
- **Clinical file SHA-256:** `465a3d7be11c2f887c853d622037fadb15d45bea40aee65bc685fffbe20cfda7`
- **RNA-seq metadata:** `metadata_repository_2026-12-31.json`
- **RNA-seq metadata SHA-256:** `72bf645f9737b6a066e563b3f2b541d0490c40d8165ebb5ec600739dd0c4a290`
- **Environment:** Python 3.12.3, pandas 3.0.6
- **Clinical file dimensions:** 1,097 patient rows × 112 columns, with 3 header lines.
- **Primary ER field:** `er_status_by_ihc`
- **Unique patient barcodes:** 1,097
- **Malformed or missing barcodes:** 0
- **Duplicate barcodes:** 0
- **Duplicate rows:** 0

This audit compares clinical ER status against GDC RNA-seq metadata. It is an audit of labels and data availability, not a final cohort-selection procedure.

## 2. ER status distribution

The original clinical ER labels were retained without modification.

| ER status | All clinical patients | Patients with primary tumour RNA-seq |
|---|---:|---:|
| Positive | 808 | 807 |
| Negative | 238 | 237 |
| [Not Evaluated] | 49 | 48 |
| Indeterminate | 2 | 2 |
| **Total** | **1,097** | **1,094** |

Blank or placeholder ER values: 0.

## 3. RNA-seq overlap

- Primary tumour RNA-seq patients: **1,095**.
- Patients matched to the clinical file: **1,094**.
- RNA-seq-only patients: **1**.
- Clinical-only patients: **3**.
- Barcode matches agree with case UUIDs, with the audit designed to stop if a UUID mismatch is detected.

The one unmatched RNA-seq patient and three unmatched clinical patients are retained as audit observations; no automatic exclusions were made.

## 4. Related ER fields

The following related clinical fields contained non-placeholder values:

| Clinical field | Records with non-placeholder values |
|---|---:|
| `er_status_ihc_Percent_Positive` | 470 |
| `er_positivity_scale_used` | 147 |
| `er_ihc_score` | 214 |
| `er_positivity_scale_other` | 242 |
| `er_positivity_method` | 215 |

These fields provide supplementary information but were not used to automatically overwrite the primary ER label.

## 5. ER records requiring review

The audit identified the following discrepancies or records requiring interpretation:

| Review category | Number of patients |
|---|---:|
| ER-positive with less than 10% staining recorded | 17 |
| ER-negative with recorded percentage other than less than 10% | 0 |
| ER-negative with IHC score of 2+ or higher | 2 |
| Indeterminate ER status with percentage recorded | 1 |

**No ER labels were automatically changed.**

The primary ER label remains `er_status_by_ihc`. These observations are retained for review rather than used as automatic relabelling or exclusion criteria.

## 6. Eligibility flags: information only

The following table summarises clinical and GDC annotations among patients with a Positive or Negative ER label and primary tumour RNA-seq data.

| Flag | Positive | Negative | Total |
|---|---:|---:|---:|
| All labelled RNA-seq patients | 807 | 237 | 1,044 |
| Clinical neoadjuvant = Yes | 13 | 0 | 13 |
| Clinical neoadjuvant unknown or discrepant | 1 | 1 | 2 |
| GDC: Neoadjuvant therapy | 7 | 0 | 7 |
| GDC: Unacceptable prior treatment | 10 | 1 | 11 |
| GDC: Prior malignancy | 16 | 0 | 16 |
| GDC: Does not meet study protocol | 1 | 0 | 1 |
| Male | 12 | 0 | 12 |

**Important interpretation notes:**

- These flags are informational and do not constitute final exclusion criteria.
- Categories can overlap; their totals must not be added together.
- Missing annotations must not automatically be interpreted as absence of a clinical condition or treatment.
- No patients were excluded on the basis of these flags during this audit.

## 7. Neoadjuvant information: source disagreements

Comparison of clinical neoadjuvant-treatment information with GDC annotations identified:

| Comparison | Number of patients |
|---|---:|
| Flagged by both clinical and GDC sources | 5 |
| Clinical Yes only | 8 |
| GDC flag only | 2 |

These disagreements are retained for further review. Neither source was automatically treated as overriding the other.

## 8. Other observations

- The `<10%` staining category cannot distinguish values below 1% from values between 1% and 9%.
- Free-text ER scale and method fields contain mixed scoring systems, thresholds and methods.
- `nte_er_status` refers to a new tumour event and was not used as the primary ER-status field.
- Clinical and GDC eligibility annotations are retained as supplementary information rather than automatic cohort exclusions.

## 9. RNA-seq metadata filter verification

All **1,231 RNA-seq metadata records** were checked against the following requirements:

| Filter | Required value | Audit result |
|---|---|---|
| Data category | Transcriptome Profiling | Verified in every record |
| Experimental strategy | RNA-Seq | Verified in every record |
| Data type | Gene Expression Quantification | Verified in every record |
| Workflow | STAR - Counts | Verified in every record |
| Access | Open | Verified in every record |
| Project | TCGA-BRCA | Not independently recorded in the JSON |

The TCGA-BRCA project filter was reported as having been applied through the GDC portal by the researcher. The downloaded metadata JSON does not independently establish this project filter.

Indirect support for the project association is provided by the clinical overlap: **1,094 of 1,095 RNA-seq patients** matched the TCGA-BRCA clinical file, with matching case UUIDs.

This indirect evidence does not replace independent verification of the original GDC portal filters.

## 10. Audit conclusion

The clinical ER-status field `er_status_by_ihc` was successfully identified and compared against primary tumour RNA-seq metadata.

The audit established:

- 1,097 clinical patient records.
- 1,095 primary tumour RNA-seq patients.
- 1,094 clinical–RNA-seq patient matches.
- 807 ER-positive patients with primary tumour RNA-seq.
- 237 ER-negative patients with primary tumour RNA-seq.
- **1,044 patients with binary ER labels and primary tumour RNA-seq data.**

The original ER labels were retained. Discrepancies and eligibility flags were documented without automatic relabelling or exclusion.

**The 1,044-patient binary ER-labelled RNA-seq overlap is an observed preliminary cohort, not a final locked study cohort.** Final inclusion and exclusion criteria will be determined only after the remaining omics modalities have been audited and their patient-level availability assessed.

## 11. Companion files and data handling

The audit process produces the following patient-level files:

- `patient_er_status_verified.csv`
- `eligibility_flags.csv`
- `er_discrepancy_review.csv`

These files contain patient-level information and should remain in the restricted local research environment. They are not included in the public repository.

The public repository contains aggregate audit findings and methodological documentation only.