# SNV/indel metadata audit: public summary (aggregate only)

TCGA-BRCA, GDC Masked Somatic Mutation, WXS, open access. Metadata only: no mutation data downloaded. No patient was excluded or relabelled. This summary contains no patient-level identifiers.

- Audit date: 2027-01-02
- Metadata JSON: `metadata.cart.2027-01-02.json`, SHA-256 `d16967f67908c478bdb30b675faff9179b0255b95070f764a7631ec8bf9d529b`
- Sample sheet: `gdc_sample_sheet.2027-01-02.tsv`, SHA-256 `774f7af2e0649dcab674a00a9b66e33b6aabf960937ce11a8bfd56af35ffc26a`
- Audit script: `snv_metadata_audit_v6.py`, SHA-256 `027f77ff9d76f8529f3a80101d80164aa4c5f45d59a3e62d756c82e428d48b23`
- Python 3.10.16

## Consistency of the metadata JSON and the sample sheet

**The JSON and the sample sheet are consistent on all explicitly compared fields, as tested by the 44 validation checks defined in the detailed audit report.** The checks cover 52,861 check-items (not 52,861 independent comparisons; each check tests many items and the same file is tested by several checks) and found 0 discrepancies. MD5 checksums and file sizes exist only in the JSON, so they could not be compared between the two files.

The statement applies to the defined validation checks and to the fields the two files share. It does not cover MD5 checksums or file sizes (JSON only), and the checksums were not recomputed.

| Measure | Count |
|---|---:|
| Files (JSON records) | 992 |
| Files (sample sheet rows) | 992 |
| Unique file IDs (JSON / sample sheet) | 992 / 992 |
| Unique patients (from barcodes) | 969 |
| Unique patient case IDs (JSON) | 969 |
| Unique tumour aliquots | 992 |
| Unique tumour samples (16-character) | 986 |
| Unique normal aliquots | 969 |

Files, aliquots, samples and patients are different counting units. Each file is one tumour-normal pair. Rows below are not additive.

## Sample types

| Tumour sample type | Files | Unique patients |
|---|---:|---:|
| 01 (Primary tumour) | 986 | 969 |
| 06 (Metastatic) | 6 | 6 |

| Normal sample type | Files | Unique patients |
|---|---:|---:|
| 10 (Blood-derived normal) | 909 | 889 |
| 11 (Solid-tissue normal) | 83 | 80 |

Patients with at least one 01 (primary) tumour file: 969. Patients with more than one file: 18.

## Callers

Based on metadata input file names (MAF contents were not inspected), 992 of 992 files list exactly MuSE, MuTect2, Pindel, VarScan2, once each.

## GDC annotations (information only)

| Annotation class | Unique patients |
|---|---:|
| Prior malignancy | 14 |
| History of unacceptable prior treatment | 10 |
| Neoadjuvant therapy | 7 |

26 unique patients carry at least one class; classes overlap. Annotations are not exclusion criteria.

## Limitations

- MD5 and file size exist only in the JSON, so they were not compared between files.
- Project is taken from the sample sheet; the JSON has no project field.
- Absence of a mutation file means missing data, not wild type.
