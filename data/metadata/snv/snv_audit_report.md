# SNV/indel metadata audit: TCGA-BRCA Masked Somatic Mutation (WXS)

Metadata only. No mutation data were downloaded. No patient was excluded and no value was changed. Patient-level detail is in `private/` and must not be published.

## 1. Provenance

- Audit date: 2027-01-02
- Metadata JSON: `metadata.cart.2027-01-02.json`, SHA-256 `d16967f67908c478bdb30b675faff9179b0255b95070f764a7631ec8bf9d529b`
- Sample sheet: `gdc_sample_sheet.2027-01-02.tsv`, SHA-256 `774f7af2e0649dcab674a00a9b66e33b6aabf960937ce11a8bfd56af35ffc26a`
- Audit script: `snv_metadata_audit_v6.py`, SHA-256 `027f77ff9d76f8529f3a80101d80164aa4c5f45d59a3e62d756c82e428d48b23`
- Python 3.10.16

## 2. Verdict

**The JSON and the sample sheet are consistent on all explicitly compared fields, as tested by the 44 validation checks defined in section 5.** The checks cover 52,861 check-items (not 52,861 independent comparisons; see section 3) and found 0 discrepancies. MD5 checksums and file sizes exist only in the JSON, so they could not be compared between the two files.

## 3. What the check numbers mean

The audit ran 44 validation checks covering 52,861 check-items. A check-item is one thing tested by one check: a file, a sample-sheet row, an identifier or an annotation. The same file is tested by many checks and some checks test whole tables, so the total is a measure of coverage, not a count of independent comparisons.

## 4. Methodology

1. Hashed both inputs and this script (SHA-256). The inputs were opened read-only.
2. **Preflight.** The run stops with a clear error, and writes nothing, if the JSON is not a list of objects, a record lacks a required field or has the wrong structure, or the sample sheet lacks a column or has a row of the wrong width.
3. Parsed the sample sheet (one row per file). `Case ID`, `Sample ID`, `Tissue Type`, `Tumor Descriptor`, `Specimen Type` and `Preservation Method` hold two comma-separated values, one per sample of the tumour-normal pair.
4. Validated every aliquot barcode against the full pattern `TCGA-TSS-PART-##V-##A-PLATE-CENTER`. Patient = first 12 characters, sample type = characters 14-15, sample = first 16 characters. The audit supports tumour sample types 01 (Primary), 02 (Recurrent) and 06 (Metastatic), as defined in the DESCRIPTOR mapping; normal sample types are 10-19.
5. Checked the callers named in each file's input file names against the expected four.
6. Matched JSON to sheet by File ID, then compared names, types, patient, sample IDs, tissue type and tumour descriptor.
7. Validated annotations (ID present, well-formed and unique; status; required fields; recognised entity_type; entity_id UUID on all three types; for all masked_somatic_mutation annotations, entity_id explicitly verified to equal the parent JSON record's file_id, while entity_submitter_id is checked only as a separate UUID; entity_id == case_id on case annotations; 20-char analyte barcode prefix matched to JSON aliquots; optional MSM case fields) before counting them.
8. Mappings (sample to patient, sample to role, barcode to UUID) are built so that a conflict is flagged, never overwritten.
9. Every failure is logged in `private/snv_discrepancies.csv` and nothing is corrected.

## 5. Validation checks

| # | Check | Item | On failure | What it verifies | Items tested | Failures | Result |
|---|---|---|---|---|---:|---:|---|
| 1 | json_structure | record | stops the run | JSON is a non-empty list of objects; every record has all required fields with usable types (file, checksum, size, filter fields, entities, analysis, workflow, input files, annotations if present). | 992 | 0 | Pass |
| 2 | tsv_columns | column | stops the run | Sample sheet has all 11 expected columns. | 11 | 0 | Pass |
| 3 | tsv_row_width | row | stops the run | Every sample-sheet row has as many fields as the header and a File ID. | 992 | 0 | Pass |
| 4 | tsv_file_id_unique | row | logged | No File ID appears twice in the sample sheet. | 992 | 0 | Pass |
| 5 | tsv_file_name_unique | row | logged | No File Name appears twice in the sample sheet. | 992 | 0 | Pass |
| 6 | tsv_project | row | logged | Project ID is TCGA-BRCA in every sample-sheet row, tested on all rows independently of the JSON. | 992 | 0 | Pass |
| 7 | tsv_pair_fields | row | logged | Case ID, Sample ID, Tissue Type, Tumor Descriptor, Specimen Type and Preservation Method each hold exactly two comma-separated values that remain non-empty after whitespace trimming. | 992 | 0 | Pass |
| 8 | tsv_sample_ids | row | logged | The two Sample IDs in a row are valid 16-character barcodes and are different from each other (no silent overwrite when mapping them). | 992 | 0 | Pass |
| 9 | json_file_id_unique | record | logged | No file_id appears twice in the JSON. | 992 | 0 | Pass |
| 10 | json_file_id_uuid | record | logged | Every JSON file_id is a well-formed UUID (regex fullmatch). | 992 | 0 | Pass |
| 11 | tsv_file_id_uuid | row | logged | Every sample-sheet File ID is a well-formed UUID (regex fullmatch). | 992 | 0 | Pass |
| 12 | json_file_name_unique | record | logged | No file_name appears twice in the JSON. | 992 | 0 | Pass |
| 13 | json_md5_format | record | logged | md5sum is 32 lower-case hexadecimal characters (format only; not recomputed). | 992 | 0 | Pass |
| 14 | json_md5_unique | record | logged | No md5sum is shared by two records. | 992 | 0 | Pass |
| 15 | json_size | record | logged | file_size is a positive integer. | 992 | 0 | Pass |
| 16 | json_filters | field | logged | Category, type, strategy, access, format, state and workflow type equal the intended selection in every record. | 6944 | 0 | Pass |
| 17 | json_callers | file | logged | Input files cover exactly the four callers MuSE, MuTect2, Pindel and VarScan2, each once; none missing, duplicated or unrecognised. | 992 | 0 | Pass |
| 18 | json_entities | file | logged | Each file has exactly two aliquot entities with valid full-length barcodes, case IDs and entity IDs. | 992 | 0 | Pass |
| 19 | json_pair | file | logged | Each file pairs one supported tumour aliquot (type 01, 02, or 06 matching DESCRIPTOR) with one normal aliquot (type 10-19). | 992 | 0 | Pass |
| 20 | json_same_patient | file | logged | Both aliquots of a file belong to the same patient barcode and the same case_id. | 992 | 0 | Pass |
| 21 | id_patient_case | identifier | logged | Patient barcode and case_id map one-to-one across all files. | 1938 | 0 | Pass |
| 22 | id_aliquot_uuid | identifier | logged | Aliquot barcode and aliquot UUID map one-to-one across all files. | 3922 | 0 | Pass |
| 23 | aliquot_single_file | file | logged | No tumour aliquot barcode is the tumour side of more than one file. | 992 | 0 | Pass |
| 24 | sample_mapping | file side | logged | Each 16-character sample ID maps to one patient only, and is never both a tumour and a normal sample. Conflicts are flagged, never overwritten. | 3939 | 0 | Pass |
| 25 | cross_file_ids | file ID | logged | The set of file IDs is identical in the JSON and the sample sheet (no missing or extra records). | 992 | 0 | Pass |
| 26 | cross_file_names | file | logged | File names are identical in the two files. | 992 | 0 | Pass |
| 27 | cross_type | file | logged | Data category and data type are identical in the two files. | 992 | 0 | Pass |
| 28 | cross_patient | file | logged | The patient barcode in both Case ID entries equals the patient from the JSON barcodes. | 992 | 0 | Pass |
| 29 | cross_samples | file | logged | The two Sample IDs equal the tumour and normal sample IDs derived from the JSON aliquot barcodes. | 992 | 0 | Pass |
| 30 | cross_tissue | file | logged | Tissue Type and Tumor Descriptor in the sheet agree with each sample's type code in the JSON. | 992 | 0 | Pass |
| 31 | ann_id_present | annotation | logged | Every annotation has a non-empty annotation_id. | 1035 | 0 | Pass |
| 32 | ann_id_uuid | annotation | logged | Every annotation_id is a well-formed UUID. | 1035 | 0 | Pass |
| 33 | ann_id_unique | annotation | logged | No annotation_id appears twice across the JSON. | 1035 | 0 | Pass |
| 34 | ann_status | annotation | logged | Every annotation status is in the expected set {Approved}. | 1035 | 0 | Pass |
| 35 | ann_fields | annotation | logged | Every annotation has a category and an entity_type. | 1035 | 0 | Pass |
| 36 | ann_entity_type_known | annotation | logged | Every annotation entity_type is a non-empty string in the recognised set {case, analyte, masked_somatic_mutation}. | 1035 | 0 | Pass |
| 37 | ann_links | annotation | logged | Every annotation links to a patient present in the JSON; file-level annotations point to their own file. | 1035 | 0 | Pass |
| 38 | ann_entity_id_uuid | annotation | logged | Every annotation entity_id is a well-formed UUID across case, analyte, and masked_somatic_mutation types. | 1035 | 0 | Pass |
| 39 | ann_analyte_barcode | annotation | logged | Every analyte annotation entity_submitter_id matches the full 20-character TCGA analyte barcode pattern. | 16 | 0 | Pass |
| 40 | ann_analyte_aliquot_link | annotation | logged | Every analyte annotation 20-character barcode prefix matches at least one aliquot barcode in the JSON metadata (analyte UUIDs are not cross-verified as they are absent from associated_entities). | 16 | 0 | Pass |
| 41 | ann_msm_submitter_uuid | annotation | logged | Every masked_somatic_mutation entity_submitter_id is a well-formed UUID (not required to equal parent file_id). | 988 | 0 | Pass |
| 42 | ann_msm_entity_id_match | annotation | logged | Every masked_somatic_mutation annotation has entity_id exactly equal to the file_id of its parent JSON record. | 988 | 0 | Pass |
| 43 | ann_msm_optional_case | annotation | logged | Optional case_id and case_submitter_id on masked_somatic_mutation annotations are validated for partial presence, null/empty values, format, and parent-record consistency. | 988 | 0 | Pass |
| 44 | ann_case_match | annotation | logged | Case-level annotations (applicable records only) have entity_id == case_id, and carry valid case_id and case_submitter_id matching the patient they are linked to. | 31 | 0 | Pass |

Not comparable between the two files:

- **MD5 checksums.** The sample sheet has no MD5 column, so 0 checksums could be compared between files. In the JSON, checks 13 and 14 verify that every MD5 is correctly formatted and that none is shared by two records. The checksums were **not recomputed**, because the mutation files were not downloaded.
- **File sizes.** The sample sheet has no size column, so 0 sizes could be compared. Check 15 verifies only that each JSON size is a positive integer.
- **Specimen Type and Preservation Method.** These two sample-sheet columns are checked for having two non-empty comma-separated values (check 7), but are **not compared against the JSON**, as there are no corresponding fields being checked in the JSON metadata.
- Row order: the sample sheet order matches the JSON order (informational).

## 6. Counting units

Counts in this report use four different units. Rows of a table are not additive unless stated.

| Unit | Meaning |
|---|---|
| File | One GDC record (one JSON record and one sample-sheet row). Each file is one tumour-normal pair. |
| Aliquot | One physical portion of material, identified by the full barcode (28 characters). |
| Sample | The 16-character barcode prefix; several aliquots can share one sample (vial). |
| Patient | The first 12 characters of the barcode; matches one case_id. |

## 7. Selection and counts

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

Each file holds exactly one tumour aliquot and one normal aliquot, so 992 files give 992 tumour-side aliquots and 969 normal-side aliquots. The two counts differ because no tumour aliquot is in two files (check 23), whereas a patient with several files shares a normal. Every patient has a single normal aliquot. The 23 files beyond the first for the 18 patients with several files therefore re-use their patient's normal aliquot, which is why 992 files give 969 normal aliquots.

Tumour aliquots are 992 but tumour samples are 986: 6 tumour samples appear in more than one file (12 files). Each such file has its own tumour aliquot, because no tumour aliquot is in two files (check 23). This is recorded, not treated as an error.

Workflow (from the JSON):

| Workflow type | Workflow version | Files |
|---|---|---:|
| Aliquot Ensemble Somatic Variant Merging and Masking | 3dd621a8745ee2b91716911604bf3f096337a9b7 | 992 |

### Callers (check 17)

Each output file merges calls from its input files. Required: exactly MuSE, MuTect2, Pindel, VarScan2, once each. The input files are controlled-access and were not downloaded; only their names in the JSON were read.

| Caller | Files containing it |
|---|---:|
| MuSE | 992 |
| MuTect2 | 992 |
| Pindel | 992 |
| VarScan2 | 992 |

| Caller set found | Files |
|---|---:|
| MuSE, MuTect2, Pindel, VarScan2 | 992 |

### Sample types and counting level

| Side | Sample type | Files | Unique aliquots | Unique samples | Unique patients |
|---|---|---:|---:|---:|---:|
| Tumour side | 01 (Primary tumour) | 986 | 986 | 980 | 969 |
| Tumour side | 06 (Metastatic) | 6 | 6 | 6 | 6 |
| Normal side | 10 (Blood-derived normal) | 909 | 889 | 889 | 889 |
| Normal side | 11 (Solid-tissue normal) | 83 | 80 | 80 | 80 |

Unique patients in a row are not additive across rows: a patient can appear under more than one type.

### Patients and repeated files

| Measure | Patients |
|---|---:|
| Patients with at least one 01 (primary) tumour file | 969 |
| Patients with only 06 (metastatic) tumour files | 0 |
| Patients with both 01 and 06 tumour files | 6 |
| Patients with more than one file | 18 |
| Patients with more than one distinct tumour aliquot | 18 |
| Patients with more than one distinct tumour sample (vial) | 17 |
| Patients with more than one distinct normal aliquot | 0 |

Files per patient: {1: 951, 2: 13, 3: 5}. Files whose tumour sample is FFPE-preserved (sample sheet): 12.

## 8. GDC annotations (information only, nobody excluded)

**Method.** Annotations are read from the `annotations` list of every JSON record. Before counting, each annotation is checked for an ID, a well-formed UUID, uniqueness, an approved status and required fields (checks 31-35). Annotations are then grouped by category. Case-level annotations describe the patient, file-level ones describe the file, analyte-level ones describe the material. A patient is counted once per class however many annotations or files carry it.

Annotation records read: 1,035. With no annotation_id: 0. Repeated annotation_id: 0. Unique annotations analysed: 1,035. Statuses: {'Approved': 1035}.

| Level | Category | Classification | Annotations |
|---|---|---|---:|
| analyte | General | Observation | 16 |
| case | History of unacceptable prior treatment related to a prior/other malignancy | Notification | 10 |
| case | Neoadjuvant therapy | Notification | 7 |
| case | Prior malignancy | Notification | 14 |
| masked_somatic_mutation | General | Notification | 988 |

| Annotation class | Annotations | Unique patients | ... of whom with a 01 tumour file |
|---|---:|---:|---:|
| Prior malignancy | 14 | 14 | 14 |
| History of unacceptable prior treatment | 10 | 10 | 10 |
| Neoadjuvant therapy | 7 | 7 | 7 |

**Overlap.** 31 patient-class memberships (14 + 10 + 7) correspond to 26 unique patients, because 5 patients belong to two classes and 0 to all three (31 - 5 - 2 x 0 = 26). Number of classes per patient: {0: 943, 1: 21, 2: 5}. The three class counts must therefore not be added.

**General annotations.** 988 file-level (masked_somatic_mutation) notifications, 16 analyte-level observations (on 16 patients), and 0 other-type General annotations (none). Text (identifiers removed):

| Note | Annotations |
|---|---:|
| Variants from SomaticSniper are not included. | 988 |
| DNA analyte UUID: <uuid> was involved in an extraction protocol deviation wherein isopropanol precipitation was used as a means of buffer exchange on the column-eluted analyte. | 10 |
| DNA analyte UUID: <uuid> was involved in an extraction protocol deviation wherein an additional column purification step was used as a means of buffer exchange on the column-eluted analyte. | 6 |

**Files without annotation records.** A file is counted as having none when its JSON record has no `annotations` key or an empty list. 4 of 992 files meet this; the other 988 each carry at least one annotation record. The file-level notification is itself an annotation record, so a file without records has no file-level notification either. Which files these are is in the `n_annotations` column of the private file-level CSV. Lack of a record here does not prove GDC holds no annotation.

## 9. Limitations

- MD5 and file size were not compared between the files, and MD5 values were not recomputed.
- The JSON has no project field; the project comes from the sample sheet `Project ID` column, which check 6 tests in every row.
- Annotations are those attached to these records; the absence of one does not prove none exists in GDC.
- A patient with no file here has missing mutation data, not a wild-type result.
- Caller coverage is judged from input file names; the input files themselves were not opened.
- Clinical data, ER status and the other omics were not used, and no intersection was computed.
- The audit describes the GDC release of the audit date.
