#!/usr/bin/env python3
"""Metadata-only audit of a GDC TCGA-BRCA Masked Somatic Mutation cart (version 6).

Compares the GDC metadata JSON with the GDC sample sheet (TSV), checks sample types,
barcodes, callers and annotations. Reads the inputs only; makes no inclusion or
exclusion decisions and never changes a value.

Usage:
    python snv_metadata_audit_v6.py metadata.json sample_sheet.tsv [output_dir] [--audit-date YYYY-MM-DD]

Outputs (output_dir, default ./snv_audit_output; e.g. ./snv_audit_v6):
    snv_audit_report.md              detailed report, aggregate counts only
    snv_audit_public_summary.md      short aggregate-only summary
    private/snv_file_level.csv       file-level detail. KEEP PRIVATE.
    private/snv_patient_level.csv    patient-level detail. KEEP PRIVATE.
    private/snv_annotations.csv      annotation detail. KEEP PRIVATE.
    private/snv_discrepancies.csv    logged check failures. KEEP PRIVATE.

Exit codes: 0 finished (discrepancies, if any, are reported); 2 inputs unusable
(missing fields or columns, malformed structure); 3 unexpected internal error.
Standard library only. Python >= 3.8.
"""
import argparse
import collections
import csv
import datetime
import hashlib
import json
import re
import sys
from pathlib import Path

# ---------------------------------------------------------------- constants
EXPECTED_JSON = {
    "data_category": "Simple Nucleotide Variation",
    "data_type": "Masked Somatic Mutation",
    "experimental_strategy": "WXS",
    "access": "open",
    "data_format": "MAF",
    "state": "released",
}
EXPECTED_WORKFLOW = "Aliquot Ensemble Somatic Variant Merging and Masking"
EXPECTED_CALLERS = ["MuSE", "MuTect2", "Pindel", "VarScan2"]
EXPECTED_ANN_STATUS = {"Approved"}
EXPECTED_ANN_ENTITY_TYPES = {"case", "analyte", "masked_somatic_mutation"}
EXPECTED_PROJECT = "TCGA-BRCA"
EXPECTED_TSV_COLUMNS = ["File ID", "File Name", "Data Category", "Data Type", "Project ID",
                        "Case ID", "Sample ID", "Tissue Type", "Tumor Descriptor",
                        "Specimen Type", "Preservation Method"]
REQUIRED_JSON = ["file_id", "file_name", "md5sum", "file_size", "associated_entities", "analysis"] + list(EXPECTED_JSON)
REQUIRED_ANALYSIS = ["workflow_type", "workflow_version", "input_files"]
ALIQUOT = re.compile(r"(?P<patient>TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})-(?P<type>[0-9]{2})(?P<vial>[A-Z])"
                     r"-(?P<portion>[0-9]{2})(?P<analyte>[A-Z])-(?P<plate>[A-Z0-9]{4})-(?P<center>[0-9]{2})")
SAMPLE16 = re.compile(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-[0-9]{2}[A-Z]")
ANALYTE20 = re.compile(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-[0-9]{2}[A-Z]-[0-9]{2}[A-Z]")
PATIENT = re.compile(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}")
HEX32 = re.compile(r"[0-9a-f]{32}")
UUID = re.compile(r"[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}", re.I)
CALLER_IN_NAME = re.compile(r"\.wxs\.([A-Za-z0-9]+)\.aliquot\.maf(\.gz)?$")
TYPE_NAMES = {"01": "Primary tumour", "02": "Recurrent", "06": "Metastatic",
              "10": "Blood-derived normal", "11": "Solid-tissue normal"}
DESCRIPTOR = {"01": "Primary", "02": "Recurrent", "06": "Metastatic"}
ANNOT_CLASSES = [
    ("prior_malignancy", "Prior malignancy", lambda a: isinstance(a.get("category"), str) and a["category"] == "Prior malignancy"),
    ("unacceptable_prior_treatment", "History of unacceptable prior treatment",
     lambda a: isinstance(a.get("category"), str) and a["category"].startswith("History of unacceptable prior treatment")),
    ("neoadjuvant", "Neoadjuvant therapy", lambda a: isinstance(a.get("category"), str) and a["category"] == "Neoadjuvant therapy"),
]

# Every check that appears in the report is defined here, so the report's table of checks
# and its counts come from the same place as the code that runs them.
# (key, item unit, "stop" = a failure ends the run / "log" = a failure is recorded, description)
CHECK_DEFS = [
    ("json_structure", "record", "stop",
     "JSON is a non-empty list of objects; every record has all required fields with usable types (file, checksum, size, filter fields, entities, analysis, workflow, input files, annotations if present)."),
    ("tsv_columns", "column", "stop", "Sample sheet has all 11 expected columns."),
    ("tsv_row_width", "row", "stop", "Every sample-sheet row has as many fields as the header and a File ID."),
    ("tsv_file_id_unique", "row", "log", "No File ID appears twice in the sample sheet."),
    ("tsv_file_name_unique", "row", "log", "No File Name appears twice in the sample sheet."),
    ("tsv_project", "row", "log", "Project ID is TCGA-BRCA in every sample-sheet row, tested on all rows independently of the JSON."),
    ("tsv_pair_fields", "row", "log", "Case ID, Sample ID, Tissue Type, Tumor Descriptor, Specimen Type and Preservation Method each hold exactly two comma-separated values that remain non-empty after whitespace trimming."),
    ("tsv_sample_ids", "row", "log", "The two Sample IDs in a row are valid 16-character barcodes and are different from each other (no silent overwrite when mapping them)."),
    ("json_file_id_unique", "record", "log", "No file_id appears twice in the JSON."),
    ("json_file_id_uuid", "record", "log", "Every JSON file_id is a well-formed UUID (regex fullmatch)."),
    ("tsv_file_id_uuid", "row", "log", "Every sample-sheet File ID is a well-formed UUID (regex fullmatch)."),
    ("json_file_name_unique", "record", "log", "No file_name appears twice in the JSON."),
    ("json_md5_format", "record", "log", "md5sum is 32 lower-case hexadecimal characters (format only; not recomputed)."),
    ("json_md5_unique", "record", "log", "No md5sum is shared by two records."),
    ("json_size", "record", "log", "file_size is a positive integer."),
    ("json_filters", "field", "log", "Category, type, strategy, access, format, state and workflow type equal the intended selection in every record."),
    ("json_callers", "file", "log", "Input files cover exactly the four callers MuSE, MuTect2, Pindel and VarScan2, each once; none missing, duplicated or unrecognised."),
    ("json_entities", "file", "log", "Each file has exactly two aliquot entities with valid full-length barcodes, case IDs and entity IDs."),
    ("json_pair", "file", "log", "Each file pairs one supported tumour aliquot (type 01, 02, or 06 matching DESCRIPTOR) with one normal aliquot (type 10-19)."),
    ("json_same_patient", "file", "log", "Both aliquots of a file belong to the same patient barcode and the same case_id."),
    ("id_patient_case", "identifier", "log", "Patient barcode and case_id map one-to-one across all files."),
    ("id_aliquot_uuid", "identifier", "log", "Aliquot barcode and aliquot UUID map one-to-one across all files."),
    ("aliquot_single_file", "file", "log", "No tumour aliquot barcode is the tumour side of more than one file."),
    ("sample_mapping", "file side", "log", "Each 16-character sample ID maps to one patient only, and is never both a tumour and a normal sample. Conflicts are flagged, never overwritten."),
    ("cross_file_ids", "file ID", "log", "The set of file IDs is identical in the JSON and the sample sheet (no missing or extra records)."),
    ("cross_file_names", "file", "log", "File names are identical in the two files."),
    ("cross_type", "file", "log", "Data category and data type are identical in the two files."),
    ("cross_patient", "file", "log", "The patient barcode in both Case ID entries equals the patient from the JSON barcodes."),
    ("cross_samples", "file", "log", "The two Sample IDs equal the tumour and normal sample IDs derived from the JSON aliquot barcodes."),
    ("cross_tissue", "file", "log", "Tissue Type and Tumor Descriptor in the sheet agree with each sample's type code in the JSON."),
    ("ann_id_present", "annotation", "log", "Every annotation has a non-empty annotation_id."),
    ("ann_id_uuid", "annotation", "log", "Every annotation_id is a well-formed UUID."),
    ("ann_id_unique", "annotation", "log", "No annotation_id appears twice across the JSON."),
    ("ann_status", "annotation", "log", "Every annotation status is in the expected set {Approved}."),
    ("ann_fields", "annotation", "log", "Every annotation has a category and an entity_type."),
    ("ann_entity_type_known", "annotation", "log", "Every annotation entity_type is a non-empty string in the recognised set {case, analyte, masked_somatic_mutation}."),
    ("ann_links", "annotation", "log", "Every annotation links to a patient present in the JSON; file-level annotations point to their own file."),
    ("ann_entity_id_uuid", "annotation", "log", "Every annotation entity_id is a well-formed UUID across case, analyte, and masked_somatic_mutation types."),
    ("ann_analyte_barcode", "annotation", "log", "Every analyte annotation entity_submitter_id matches the full 20-character TCGA analyte barcode pattern."),
    ("ann_analyte_aliquot_link", "annotation", "log", "Every analyte annotation 20-character barcode prefix matches at least one aliquot barcode in the JSON metadata (analyte UUIDs are not cross-verified as they are absent from associated_entities)."),
    ("ann_msm_submitter_uuid", "annotation", "log", "Every masked_somatic_mutation entity_submitter_id is a well-formed UUID (not required to equal parent file_id)."),
    ("ann_msm_entity_id_match", "annotation", "log", "Every masked_somatic_mutation annotation has entity_id exactly equal to the file_id of its parent JSON record."),
    ("ann_msm_optional_case", "annotation", "log", "Optional case_id and case_submitter_id on masked_somatic_mutation annotations are validated for partial presence, null/empty values, format, and parent-record consistency."),
    ("ann_case_match", "annotation", "log", "Case-level annotations (applicable records only) have entity_id == case_id, and carry valid case_id and case_submitter_id matching the patient they are linked to."),
]
CHECK_KEYS = [c[0] for c in CHECK_DEFS]


class AuditError(Exception):
    """Inputs unusable: reported cleanly, exit code 2."""


# ---------------------------------------------------------------- helpers
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def md_table(headers, rows):
    numeric = re.compile(r"[0-9][0-9,.]*( / [0-9,.]+)?")
    right = [i > 0 and bool(rows) and all(numeric.fullmatch(str(r[i])) for r in rows) for i in range(len(headers))]
    out = ["| " + " | ".join(headers) + " |",
           "|" + "|".join("---:" if right[i] else "---" for i in range(len(headers))) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


def scrub(text):
    """Remove barcodes and UUIDs from free text before it goes in a report."""
    text = re.sub(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}(-[0-9A-Za-z-]*)?", "<barcode>", str(text))
    return UUID.sub("<uuid>", text)


def write_csv(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def empty(v):
    return v is None or v == "" or v == []


def stop_if(errors, what):
    if errors:
        shown = "\n  ".join(errors[:25])
        more = f"\n  ... and {len(errors) - 25} more" if len(errors) > 25 else ""
        raise AuditError(f"{what}: {len(errors)} problem(s). Nothing was audited or written.\n  {shown}{more}")


# ---------------------------------------------------------------- loading and preflight
def load_json(path):
    try:
        records = json.loads(Path(path).read_text(encoding="utf-8"))
    except OSError as exc:
        raise AuditError(f"cannot read {path}: {exc}")
    except ValueError as exc:
        raise AuditError(f"metadata JSON cannot be parsed: {exc}")
    if not isinstance(records, list) or not records:
        raise AuditError("metadata JSON must be a non-empty list of file records")
    return records


def preflight_json(records):
    errors = []
    for i, r in enumerate(records):
        if not isinstance(r, dict):
            errors.append(f"record {i}: not an object")
            continue
        tag = f"record {i}"
        for k in REQUIRED_JSON:
            if k not in r or empty(r[k]):
                errors.append(f"{tag}: missing or empty field '{k}'")
        if not isinstance(r.get("file_id"), str):
            errors.append(f"{tag}: file_id is not a string")
        if not isinstance(r.get("md5sum"), str):
            errors.append(f"{tag}: md5sum is not a string")
        if not isinstance(r.get("file_name"), str):
            errors.append(f"{tag}: file_name is not a string")
        fsize = r.get("file_size")
        if not (isinstance(fsize, int) and not isinstance(fsize, bool) and fsize > 0):
            errors.append(f"{tag}: file_size must be a positive integer")
        for fk in EXPECTED_JSON:
            if not isinstance(r.get(fk), str):
                errors.append(f"{tag}: {fk} is not a string")
        ents = r.get("associated_entities")
        if ents is not None and not (isinstance(ents, list) and all(isinstance(e, dict) for e in ents)):
            errors.append(f"{tag}: associated_entities must be a list of objects")
        an = r.get("analysis")
        if an is not None:
            if not isinstance(an, dict):
                errors.append(f"{tag}: analysis is not an object")
            else:
                for k in REQUIRED_ANALYSIS:
                    if k not in an or empty(an[k]):
                        errors.append(f"{tag}: missing or empty analysis.{k}")
                if not isinstance(an.get("workflow_type"), str):
                    errors.append(f"{tag}: analysis.workflow_type is not a string")
                if not isinstance(an.get("workflow_version"), str):
                    errors.append(f"{tag}: analysis.workflow_version is not a string")
                inputs = an.get("input_files")
                if inputs is not None and not (isinstance(inputs, list) and all(isinstance(x, dict) for x in inputs)):
                    errors.append(f"{tag}: analysis.input_files must be a list of objects")
        ann = r.get("annotations")
        if ann is not None:
            if not (isinstance(ann, list) and all(isinstance(a, dict) for a in ann)):
                errors.append(f"{tag}: annotations must be a list of objects")
            else:
                for j, a in enumerate(ann):
                    if "status" in a and a["status"] is not None and not isinstance(a["status"], str):
                        errors.append(f"{tag}: annotations[{j}].status is not a string")
                    if "classification" in a and a["classification"] is not None and not isinstance(a["classification"], str):
                        errors.append(f"{tag}: annotations[{j}].classification is not a string")
                    if "category" in a and a["category"] is not None and not isinstance(a["category"], str):
                        errors.append(f"{tag}: annotations[{j}].category is not a string")
                    if "entity_type" in a and a["entity_type"] is not None and not isinstance(a["entity_type"], str):
                        errors.append(f"{tag}: annotations[{j}].entity_type is not a string")
                    if "entity_submitter_id" in a and a["entity_submitter_id"] is not None and not isinstance(a["entity_submitter_id"], str):
                        errors.append(f"{tag}: annotations[{j}].entity_submitter_id is not a string")
    stop_if(errors, "Metadata JSON is malformed or incomplete")


def load_tsv(path):
    try:
        with open(path, newline="", encoding="utf-8") as f:
            lines = list(csv.reader(f, delimiter="\t"))
    except OSError as exc:
        raise AuditError(f"cannot read {path}: {exc}")
    except UnicodeDecodeError as exc:
        raise AuditError(f"sample sheet is not valid UTF-8: {exc}")
    if not lines:
        raise AuditError("sample sheet is empty")
    return lines


def preflight_tsv(lines):
    header = lines[0]
    missing = [c for c in EXPECTED_TSV_COLUMNS if c not in header]
    stop_if(["missing column '%s'" % c for c in missing], "Sample sheet is missing required columns")
    if len(set(header)) != len(header):
        raise AuditError("sample sheet has repeated column names")
    errors, rows = [], []
    for n, row in enumerate(lines[1:], start=2):
        if not row:
            continue      # blank line
        if len(row) != len(header):
            errors.append(f"line {n}: {len(row)} fields, header has {len(header)}")
            continue
        d = dict(zip(header, row))
        if not d["File ID"].strip():
            errors.append(f"line {n}: empty File ID")
        d["_line"] = n
        rows.append(d)
    stop_if(errors, "Sample sheet has malformed rows")
    if not rows:
        raise AuditError("sample sheet has no data rows")
    return header, rows


# ---------------------------------------------------------------- audit
def audit(records, header, tsv_rows, args, jpath, tpath, out):
    disc = []
    totals = collections.OrderedDict((k, 0) for k in CHECK_KEYS)

    def tally(key, n=1):
        totals[key] += n

    def flag(key, file_id, detail):
        assert key in totals, key
        disc.append((key, file_id, detail))

    tally("json_structure", len(records))
    tally("tsv_columns", len(EXPECTED_TSV_COLUMNS))
    tally("tsv_row_width", len(tsv_rows))

    # ---- sample sheet, every row
    tsv = collections.OrderedDict()
    tally("tsv_file_id_unique", len(tsv_rows))
    tally("tsv_file_id_uuid", len(tsv_rows))
    tally("tsv_file_name_unique", len(tsv_rows))
    tally("tsv_project", len(tsv_rows))
    tally("tsv_pair_fields", len(tsv_rows))
    tally("tsv_sample_ids", len(tsv_rows))
    name_count = collections.Counter(d["File Name"] for d in tsv_rows)
    project_counts = collections.Counter(d["Project ID"] for d in tsv_rows)
    for d in tsv_rows:
        fid = d["File ID"].strip()
        if not UUID.fullmatch(fid):
            flag("tsv_file_id_uuid", fid, f"line {d['_line']}: malformed File ID {fid!r}")
        if fid in tsv:
            flag("tsv_file_id_unique", fid, f"line {d['_line']}: repeated File ID (first occurrence kept)")
        else:
            tsv[fid] = d
        if name_count[d["File Name"]] > 1:
            flag("tsv_file_name_unique", fid, f"line {d['_line']}: {d['File Name']}")
        if d["Project ID"] != EXPECTED_PROJECT:
            flag("tsv_project", fid, f"line {d['_line']}: Project ID {d['Project ID']!r}")
        pair_cols = ["Case ID", "Sample ID", "Tissue Type", "Tumor Descriptor", "Specimen Type", "Preservation Method"]
        bad = [c for c in pair_cols if len(d[c].split(",")) != 2 or not all(x.strip() for x in d[c].split(","))]
        if bad:
            flag("tsv_pair_fields", fid, f"line {d['_line']}: not two values in " + ", ".join(bad))
        samples = [s.strip() for s in d["Sample ID"].split(",")]
        if len(samples) == 2:
            if not all(SAMPLE16.fullmatch(s) for s in samples) or samples[0] == samples[1]:
                flag("tsv_sample_ids", fid, f"line {d['_line']}: {samples}")
        else:
            flag("tsv_sample_ids", fid, f"line {d['_line']}: {len(samples)} sample IDs")

    # ---- JSON, every record
    jrec = collections.OrderedDict()
    tally("json_file_id_unique", len(records))
    tally("json_file_id_uuid", len(records))
    for i, r in enumerate(records):
        fid = r["file_id"]
        if not (isinstance(fid, str) and UUID.fullmatch(fid)):
            flag("json_file_id_uuid", str(fid), f"record {i}: malformed file_id {fid!r}")
        if fid in jrec:
            flag("json_file_id_unique", fid, f"record {i}: repeated file_id (first occurrence kept)")
        else:
            jrec[fid] = r
    tally("json_file_name_unique", len(jrec))
    tally("json_md5_format", len(jrec))
    tally("json_md5_unique", len(jrec))
    tally("json_size", len(jrec))
    tally("json_filters", len(jrec) * (len(EXPECTED_JSON) + 1))
    tally("json_callers", len(jrec))
    fn_count = collections.Counter(r["file_name"] for r in jrec.values())
    md5_count = collections.Counter(r["md5sum"] for r in jrec.values())
    workflows = collections.Counter()
    caller_files = collections.Counter()
    caller_sets = collections.Counter()
    for fid, r in jrec.items():
        if fn_count[r["file_name"]] > 1:
            flag("json_file_name_unique", fid, str(r["file_name"]))
        if not (isinstance(r["md5sum"], str) and HEX32.fullmatch(r["md5sum"])):
            flag("json_md5_format", fid, repr(r["md5sum"]))
        if md5_count[r["md5sum"]] > 1:
            flag("json_md5_unique", fid, f"md5 shared by {md5_count[r['md5sum']]} records")
        size = r["file_size"]
        if not (isinstance(size, int) and not isinstance(size, bool) and size > 0):
            flag("json_size", fid, repr(size))
        for k, want in EXPECTED_JSON.items():
            if r[k] != want:
                flag("json_filters", fid, f"{k}={r[k]!r}")
        an = r["analysis"]
        workflows[(an["workflow_type"], an["workflow_version"])] += 1
        if an["workflow_type"] != EXPECTED_WORKFLOW:
            flag("json_filters", fid, f"workflow_type={an['workflow_type']!r}")
        found = []
        for inp in an["input_files"]:
            m = CALLER_IN_NAME.search(str(inp.get("file_name", "")))
            found.append(m.group(1) if m else None)
        cnt = collections.Counter(found)
        problems = []
        problems += ["missing " + c for c in EXPECTED_CALLERS if cnt[c] == 0]
        problems += [f"{c} appears {n} times" for c, n in sorted(cnt.items(), key=str) if c in EXPECTED_CALLERS and n > 1]
        problems += [f"unrecognised caller {c!r}" for c in sorted(k for k in cnt if k not in EXPECTED_CALLERS and k is not None)]
        if None in cnt:
            problems.append(f"{cnt[None]} input file name(s) with no recognisable caller")
        if problems:
            flag("json_callers", fid, "; ".join(problems))
        for c in set(found):
            caller_files[c] += 1
        caller_sets[", ".join(sorted(str(x) for x in found))] += 1

    # ---- entities and barcodes
    parsed = {}
    for fid, r in jrec.items():
        tally("json_entities")
        ents = r["associated_entities"]
        good = []
        for e in ents:
            bc = e.get("entity_submitter_id")
            m = ALIQUOT.fullmatch(bc) if isinstance(bc, str) else None
            cid, eid = e.get("case_id"), e.get("entity_id")
            if (not m or e.get("entity_type") != "aliquot"
                    or not isinstance(cid, str) or not UUID.fullmatch(cid)
                    or not isinstance(eid, str) or not UUID.fullmatch(eid)):
                flag("json_entities", fid, f"bad entity {bc!r}")
            else:
                good.append(dict(barcode=bc, type=m["type"], patient=m["patient"], sample16=bc[:16],
                                 case_id=cid.lower(), aliquot_id=eid.lower()))
        if len(ents) != 2 or len(good) != 2:
            flag("json_entities", fid, f"{len(ents)} entities, {len(good)} valid")
            continue
        tally("json_pair")
        tum = [g for g in good if g["type"] in DESCRIPTOR]
        nor = [g for g in good if 10 <= int(g["type"]) < 20]
        if len(tum) != 1 or len(nor) != 1:
            flag("json_pair", fid, "unsupported or invalid sample types " + ",".join(g["type"] for g in good))
            continue
        tally("json_same_patient")
        if good[0]["patient"] != good[1]["patient"] or good[0]["case_id"] != good[1]["case_id"]:
            flag("json_same_patient", fid, "patient or case_id differ between the two aliquots")
            continue
        parsed[fid] = dict(patient=tum[0]["patient"], case_id=tum[0]["case_id"], tumour=tum[0], normal=nor[0])

    pat_cases, case_pats = collections.defaultdict(set), collections.defaultdict(set)
    bc_ids, id_bcs = collections.defaultdict(set), collections.defaultdict(set)
    for p in parsed.values():
        pat_cases[p["patient"]].add(p["case_id"])
        case_pats[p["case_id"]].add(p["patient"])
        for g in (p["tumour"], p["normal"]):
            bc_ids[g["barcode"]].add(g["aliquot_id"])
            id_bcs[g["aliquot_id"]].add(g["barcode"])
    tally("id_patient_case", len(pat_cases) + len(case_pats))
    for pat, cs in pat_cases.items():
        if len(cs) != 1:
            flag("id_patient_case", "", f"{pat}: {len(cs)} case_ids")
    for c, ps in case_pats.items():
        if len(ps) != 1:
            flag("id_patient_case", "", f"{c}: {len(ps)} patient barcodes")
    tally("id_aliquot_uuid", len(bc_ids) + len(id_bcs))
    for bc, ids in bc_ids.items():
        if len(ids) != 1:
            flag("id_aliquot_uuid", "", f"{bc}: {len(ids)} UUIDs")
    for i, bcs in id_bcs.items():
        if len(bcs) != 1:
            flag("id_aliquot_uuid", "", f"{i}: {len(bcs)} barcodes")

    # tumour aliquot reuse; sample -> patient mapping without overwriting
    tum_files = collections.defaultdict(list)
    tally("aliquot_single_file", len(parsed))
    for fid, p in parsed.items():
        tum_files[p["tumour"]["barcode"]].append(fid)
    for bc, fl in tum_files.items():
        if len(fl) > 1:
            for fid in fl:
                flag("aliquot_single_file", fid, f"tumour aliquot {bc} is in {len(fl)} files")
    sample_patient, sample_roles = {}, collections.defaultdict(set)
    tally("sample_mapping", 2 * len(parsed))
    for fid, p in parsed.items():
        for role in ("tumour", "normal"):
            s = p[role]["sample16"]
            if s in sample_patient and sample_patient[s] != p["patient"]:
                flag("sample_mapping", fid, f"{s} maps to {sample_patient[s]} and {p['patient']}")
            else:
                sample_patient.setdefault(s, p["patient"])
            sample_roles[s].add(role)
    tally("sample_mapping", len(sample_roles))
    for s, roles in sample_roles.items():
        if len(roles) > 1:
            flag("sample_mapping", "", f"{s} is both a tumour and a normal sample")

    # ------------------------------------------------------------ JSON vs sample sheet
    json_ids, tsv_ids = set(jrec), set(tsv)
    tally("cross_file_ids", len(json_ids | tsv_ids))
    for fid in sorted(json_ids - tsv_ids):
        flag("cross_file_ids", fid, "in JSON, not in sample sheet")
    for fid in sorted(tsv_ids - json_ids):
        flag("cross_file_ids", fid, "in sample sheet, not in JSON")
    common = sorted(json_ids & tsv_ids)
    for k in ("cross_file_names", "cross_type"):
        tally(k, len(common))
    tumour_preservation = {}
    for fid in common:
        r, d = jrec[fid], tsv[fid]
        if r["file_name"] != d["File Name"]:
            flag("cross_file_names", fid, f"{r['file_name']} vs {d['File Name']}")
        if (r["data_category"], r["data_type"]) != (d["Data Category"], d["Data Type"]):
            flag("cross_type", fid, "data category or data type differs")
        p = parsed.get(fid)
        if p is None:
            continue   # already flagged by the entity checks
        tally("cross_patient")
        cases = [c.strip() for c in d["Case ID"].split(",")]
        if len(cases) != 2 or set(cases) != {p["patient"]}:
            flag("cross_patient", fid, f"sheet {cases} vs JSON {p['patient']}")
        tally("cross_samples")
        samples = [s.strip() for s in d["Sample ID"].split(",")]
        want = sorted([p["tumour"]["sample16"], p["normal"]["sample16"]])
        if len(samples) != 2 or sorted(samples) != want:
            flag("cross_samples", fid, f"sheet {samples} vs JSON {want}")
            continue
        tally("cross_tissue")
        tissue = [s.strip() for s in d["Tissue Type"].split(",")]
        desc = [s.strip() for s in d["Tumor Descriptor"].split(",")]
        pres = [s.strip() for s in d["Preservation Method"].split(",")]
        if not (len(tissue) == len(desc) == len(pres) == 2) or samples[0] == samples[1]:
            flag("cross_tissue", fid, "paired fields cannot be matched to two distinct samples")
            continue
        by_sample = {}
        for s, t, de, pr in zip(samples, tissue, desc, pres):
            by_sample[s] = (t, de, pr)      # safe: the two sample IDs were verified distinct
        for g, exp_t in ((p["tumour"], "Tumor"), (p["normal"], "Normal")):
            exp_d = DESCRIPTOR.get(g["type"], "?") if exp_t == "Tumor" else "Not Applicable"
            got = by_sample[g["sample16"]]
            if (got[0], got[1]) != (exp_t, exp_d):
                flag("cross_tissue", fid, f"{g['sample16']}: sheet {got[:2]} vs type code {g['type']} -> {(exp_t, exp_d)}")
        tumour_preservation[fid] = by_sample[p["tumour"]["sample16"]][2]

    # ------------------------------------------------------------ counts by level
    files = list(parsed.values())
    patients = {p["patient"] for p in files}
    level_rows = []
    for side, label in (("tumour", "Tumour side"), ("normal", "Normal side")):
        for code in sorted({p[side]["type"] for p in files}):
            sub = [p for p in files if p[side]["type"] == code]
            level_rows.append((label, f"{code} ({TYPE_NAMES.get(code, 'other')})", len(sub),
                               len({p[side]["barcode"] for p in sub}), len({p[side]["sample16"] for p in sub}),
                               len({p["patient"] for p in sub})))
    files_per_patient = collections.Counter(p["patient"] for p in files)
    by_pat = collections.defaultdict(list)
    for p in files:
        by_pat[p["patient"]].append(p)
    pat_rows = []
    multi_tumour_aliquot = multi_tumour_sample = multi_normal = only06 = both = has01 = 0
    for pat in sorted(by_pat):
        fl = by_pat[pat]
        n01 = sum(1 for p in fl if p["tumour"]["type"] == "01")
        n06 = sum(1 for p in fl if p["tumour"]["type"] == "06")
        ta, ts = len({p["tumour"]["barcode"] for p in fl}), len({p["tumour"]["sample16"] for p in fl})
        multi_tumour_aliquot += ta > 1
        multi_tumour_sample += ts > 1
        multi_normal += len({p["normal"]["barcode"] for p in fl}) > 1
        has01 += n01 > 0
        only06 += (n01 == 0 and n06 > 0)
        both += (n01 > 0 and n06 > 0)
        pat_rows.append(dict(patient=pat, n_files=len(fl), n01=n01, n06=n06, ta=ta, ts=ts,
                             normals=";".join(sorted({p["normal"]["type"] for p in fl}))))
    n_tumour_aliquots = len({p["tumour"]["barcode"] for p in files})
    n_tumour_samples = len({p["tumour"]["sample16"] for p in files})
    n_normal_aliquots = len({p["normal"]["barcode"] for p in files})
    tsamp_count = collections.Counter(p["tumour"]["sample16"] for p in files)
    shared_tumour_samples = sum(1 for n in tsamp_count.values() if n > 1)
    files_in_shared = sum(n for n in tsamp_count.values() if n > 1)
    ffpe_tumour = sum(1 for v in tumour_preservation.values() if v == "FFPE")

    # ------------------------------------------------------------ annotations
    ann, all_ann, ann_seen, ann_records, ann_no_id, ann_dup = {}, [], collections.Counter(), 0, 0, 0
    tally_keys = ("ann_id_present", "ann_id_uuid", "ann_id_unique", "ann_status", "ann_fields", "ann_entity_type_known", "ann_links", "ann_entity_id_uuid")
    for r in records:
        for j, a in enumerate(r.get("annotations") or []):
            ann_records += 1
            fid = r["file_id"]
            aid = a.get("annotation_id")
            for k in tally_keys:
                tally(k)
            is_dup = False
            if not isinstance(aid, str) or not aid.strip():
                ann_no_id += 1
                flag("ann_id_present", fid, f"annotation {j} has no annotation_id")
                flag("ann_id_uuid", fid, f"annotation {j}: missing or empty annotation_id fails UUID check")
                aid = f"<no-id:{fid}:{j}>"
            else:
                if not UUID.fullmatch(aid):
                    flag("ann_id_uuid", fid, f"annotation_id {aid!r}")
                ann_seen[aid] += 1
                if ann_seen[aid] > 1:
                    is_dup = True
                    ann_dup += 1
                    flag("ann_id_unique", fid, f"annotation_id {aid} repeated")
            if a.get("status") not in EXPECTED_ANN_STATUS:
                flag("ann_status", fid, f"annotation {aid}: status {a.get('status')!r}")
            raw_et = a.get("entity_type")
            if not isinstance(raw_et, str) or not raw_et.strip() or raw_et not in EXPECTED_ANN_ENTITY_TYPES:
                flag("ann_entity_type_known", fid, f"annotation {aid}: missing, non-string, or unrecognised entity_type {raw_et!r}")
            if (not isinstance(a.get("category"), str) or not a.get("category").strip()
                    or not isinstance(a.get("entity_type"), str) or not a.get("entity_type").strip()):
                flag("ann_fields", fid, f"annotation {aid}: category or entity_type missing or non-string")
                a = dict(a, category=str(a.get("category") or "(missing)"), entity_type=str(a.get("entity_type") or "(missing)"))
            # Validate entity_id as UUID across all annotation types
            ent_id = a.get("entity_id")
            if not (isinstance(ent_id, str) and UUID.fullmatch(ent_id)):
                flag("ann_entity_id_uuid", fid, f"annotation {aid} ({a['entity_type']}): invalid entity_id {ent_id!r}")
            a_rec = dict(a, _file=fid, _aid=aid)
            all_ann.append(a_rec)
            if not is_dup:
                ann[aid] = a_rec
    ann_pat = {}
    msm_opt_counts = collections.Counter()
    for a in all_ann:
        aid = a["_aid"]
        et, sub = a["entity_type"], a.get("entity_submitter_id", "")
        fid = a["_file"]
        if et == "masked_somatic_mutation":
            tally("ann_msm_submitter_uuid")
            tally("ann_msm_entity_id_match")
            tally("ann_msm_optional_case")
            p = parsed.get(fid)
            pat_val = p["patient"] if p else None
            ann_pat.setdefault(aid, pat_val)
            if a.get("entity_id") != fid:
                flag("ann_msm_entity_id_match", fid, f"annotation {aid}: entity_id {a.get('entity_id')!r} != parent file_id {fid!r}")
            if not (isinstance(sub, str) and UUID.fullmatch(sub)):
                flag("ann_msm_submitter_uuid", fid, f"annotation {aid}: entity_submitter_id not a valid UUID")
            # Six optional case_id / case_submitter_id cases
            has_cid = "case_id" in a
            has_csub = "case_submitter_id" in a
            cid_val = a.get("case_id")
            csub_val = a.get("case_submitter_id")
            if not has_cid and not has_csub:
                msm_opt_counts["both_absent"] += 1
            elif has_cid != has_csub:
                msm_opt_counts["only_one_present"] += 1
                flag("ann_msm_optional_case", fid, f"annotation {aid}: only one of case_id/case_submitter_id present")
            elif cid_val is None or cid_val == "" or csub_val is None or csub_val == "":
                msm_opt_counts["present_null_or_empty"] += 1
                flag("ann_msm_optional_case", fid, f"annotation {aid}: case_id or case_submitter_id is null or empty")
            elif not (isinstance(cid_val, str) and UUID.fullmatch(cid_val) and isinstance(csub_val, str) and PATIENT.fullmatch(csub_val)):
                msm_opt_counts["present_malformed"] += 1
                flag("ann_msm_optional_case", fid, f"annotation {aid}: malformed case_id or case_submitter_id")
            elif p is None or cid_val.lower() != p["case_id"] or csub_val != p["patient"]:
                msm_opt_counts["inconsistent_with_parent"] += 1
                flag("ann_msm_optional_case", fid, f"annotation {aid}: optional case fields inconsistent with parent record")
            else:
                msm_opt_counts["both_present_valid"] += 1
        elif et == "analyte":
            tally("ann_analyte_barcode")
            tally("ann_analyte_aliquot_link")
            if not (isinstance(sub, str) and ANALYTE20.fullmatch(sub)):
                flag("ann_analyte_barcode", fid, f"annotation {aid}: invalid 20-char analyte barcode {sub!r}")
                flag("ann_analyte_aliquot_link", fid, f"annotation {aid}: cannot match invalid analyte barcode to aliquot")
                pat_val = None
                ann_pat.setdefault(aid, pat_val)
            else:
                pat_val = sub[:12]
                ann_pat.setdefault(aid, pat_val)
                aliquot_prefixes = {bc[:20] for bc in bc_ids}
                if sub not in aliquot_prefixes:
                    flag("ann_analyte_aliquot_link", fid, f"annotation {aid}: analyte barcode {sub} matches no aliquot in JSON metadata")
        else:
            m = PATIENT.fullmatch(sub) if isinstance(sub, str) else None
            pat_val = m.group(0) if m else None
            ann_pat.setdefault(aid, pat_val)
        if pat_val is None or pat_val not in patients:
            flag("ann_links", fid, f"annotation {aid}: no matching patient")
        if et == "case":
            tally("ann_case_match")
            want_case = next(iter(pat_cases.get(pat_val, [])), None)
            csub_val = a.get("case_submitter_id")
            cid_val = a.get("case_id")
            eid_val = a.get("entity_id")
            if (not isinstance(cid_val, str) or not UUID.fullmatch(cid_val)
                    or not isinstance(eid_val, str) or eid_val.lower() != cid_val.lower()
                    or cid_val.lower() != want_case
                    or not isinstance(csub_val, str) or not PATIENT.fullmatch(csub_val)
                    or csub_val != pat_val):
                flag("ann_case_match", fid, f"annotation {aid}: entity_id != case_id or invalid/mismatched case_id/case_submitter_id")
    cat_rows = collections.Counter((a["entity_type"], a["category"], a.get("classification", "")) for a in ann.values())
    status_counts = collections.Counter(a.get("status") for a in ann.values())
    files_without_ann = sum(1 for r in jrec.values() if not r.get("annotations"))
    flags_by_pat = {pat: {k: False for k, _, _ in ANNOT_CLASSES} for pat in patients}
    for aid, a in ann.items():
        for key, _, test in ANNOT_CLASSES:
            if test(a) and ann_pat.get(aid) in flags_by_pat:
                flags_by_pat[ann_pat[aid]][key] = True
    general_file = sum(1 for a in ann.values() if a["entity_type"] == "masked_somatic_mutation" and a["category"] == "General")
    general_analyte = [aid for aid, a in ann.items() if a["category"] == "General" and a["entity_type"] == "analyte"]
    general_analyte_pats = {ann_pat[aid] for aid in general_analyte}
    general_other_types = collections.Counter(
        a["entity_type"] for a in ann.values()
        if a["category"] == "General" and a["entity_type"] not in ("masked_somatic_mutation", "analyte")
    )
    note_counts = collections.Counter(scrub(a.get("notes", "")) for a in ann.values() if a["category"] == "General")
    ann_pat_rows = []
    for key, label, test in ANNOT_CLASSES:
        ps = {p for p, f in flags_by_pat.items() if f[key]}
        ann_pat_rows.append((label, sum(1 for a in ann.values() if test(a)), len(ps),
                             len({p for p in ps if any(x["tumour"]["type"] == "01" for x in by_pat[p])})))
    memberships = sum(r[2] for r in ann_pat_rows)
    any_flag = sum(1 for f in flags_by_pat.values() if any(f.values()))
    flag_combo = collections.Counter(sum(f.values()) for f in flags_by_pat.values())

    # ------------------------------------------------------------ private CSVs
    priv = out / "private"
    write_csv(priv / "snv_file_level.csv",
              ["file_id", "patient_barcode", "tumour_aliquot", "tumour_sample_type", "normal_aliquot",
               "normal_sample_type", "in_sample_sheet", "n_annotations"],
              [[fid, p["patient"], p["tumour"]["barcode"], p["tumour"]["type"], p["normal"]["barcode"],
                p["normal"]["type"], "Yes" if fid in tsv else "No", len(jrec[fid].get("annotations") or [])]
               for fid, p in sorted(parsed.items())])
    write_csv(priv / "snv_patient_level.csv",
              ["patient_barcode", "n_files", "n_primary_01_tumour_files", "n_metastatic_06_tumour_files",
               "n_unique_tumour_aliquots", "n_unique_tumour_samples", "normal_sample_types",
               "gdc_prior_malignancy", "gdc_unacceptable_prior_treatment", "gdc_neoadjuvant"],
              [[r["patient"], r["n_files"], r["n01"], r["n06"], r["ta"], r["ts"], r["normals"]]
               + ["Yes" if flags_by_pat[r["patient"]][k] else "No" for k, _, _ in ANNOT_CLASSES] for r in pat_rows])
    write_csv(priv / "snv_annotations.csv",
              ["annotation_id", "patient_barcode", "entity_type", "category", "classification", "status", "notes"],
              [[aid, ann_pat[aid], a["entity_type"], a["category"], a.get("classification", ""),
                a.get("status", ""), a.get("notes", "")] for aid, a in sorted(ann.items())])
    write_csv(priv / "snv_discrepancies.csv", ["check", "file_id", "detail"], sorted(disc))

    # ------------------------------------------------------------ verdict and reports
    failed = collections.Counter(c for c, _, _ in disc)
    n_checks, n_items = len(CHECK_DEFS), sum(totals.values())
    if not disc:
        verdict = (f"**The JSON and the sample sheet are consistent on all explicitly compared fields, as tested by the "
                   f"{n_checks} validation checks defined in section 5.** The checks cover {n_items:,} check-items "
                   f"(not {n_items:,} independent comparisons; see section 3) and found 0 discrepancies. "
                   "MD5 checksums and file sizes exist only in the JSON, so they could not be compared between the two files.")
    else:
        verdict = (f"**The JSON and the sample sheet are NOT fully consistent: {len(disc)} discrepancies were found "
                   f"by {len(failed)} of the {n_checks} validation checks.** See `private/snv_discrepancies.csv`. "
                   "Nothing was corrected.")
    num = {k: i + 1 for i, k in enumerate(CHECK_KEYS)}     # check numbers used in the prose below
    script_sha = sha256(Path(__file__))
    head = [f"- Audit date: {args.audit_date}",
            f"- Metadata JSON: `{Path(jpath).name}`, SHA-256 `{sha256(jpath)}`",
            f"- Sample sheet: `{Path(tpath).name}`, SHA-256 `{sha256(tpath)}`",
            f"- Audit script: `{Path(__file__).name}`, SHA-256 `{script_sha}`",
            f"- Python {sys.version.split()[0]}"]
    check_rows = [(i + 1, k, unit, "stops the run" if kind == "stop" else "logged", desc, totals[k], failed.get(k, 0),
                   "Pass" if not failed.get(k, 0) else "FAIL")
                  for i, (k, unit, kind, desc) in enumerate(CHECK_DEFS)]
    sel_rows = [("Files (JSON records)", len(records)), ("Files (sample sheet rows)", len(tsv_rows)),
                ("Unique file IDs (JSON / sample sheet)", f"{len(jrec)} / {len(tsv)}"),
                ("Unique patients (from barcodes)", len(patients)),
                ("Unique patient case IDs (JSON)", len(case_pats)),
                ("Unique tumour aliquots", n_tumour_aliquots),
                ("Unique tumour samples (16-character)", n_tumour_samples),
                ("Unique normal aliquots", n_normal_aliquots)]
    multi_files = sum(1 for n in files_per_patient.values() if n > 1)
    normal_note = (f"Because {multi_normal} patients have more than one distinct normal aliquot, the difference is not fully "
                   "explained by repeated patients; see the private file-level CSV." if multi_normal else
                   f"Every patient has a single normal aliquot. The {len(files) - n_normal_aliquots} files beyond the first for "
                   f"the {multi_files} patients with several files therefore re-use their patient's normal aliquot, which is why "
                   f"{len(files)} files give {n_normal_aliquots} normal aliquots.")
    ann_note = (f"{memberships} patient-class memberships ({' + '.join(str(r[2]) for r in ann_pat_rows)}) correspond to "
                f"{any_flag} unique patients, because {flag_combo.get(2, 0)} patients belong to two classes and "
                f"{flag_combo.get(3, 0)} to all three ({memberships} - {flag_combo.get(2, 0)} - 2 x {flag_combo.get(3, 0)} = {any_flag}).")

    rep = ["# SNV/indel metadata audit: TCGA-BRCA Masked Somatic Mutation (WXS)", "",
           "Metadata only. No mutation data were downloaded. No patient was excluded and no value was changed. "
           "Patient-level detail is in `private/` and must not be published.", "",
           "## 1. Provenance", ""] + head + ["", "## 2. Verdict", "", verdict, "",
           "## 3. What the check numbers mean", "",
           f"The audit ran {n_checks} validation checks covering {n_items:,} check-items. A check-item is one thing tested by one "
           "check: a file, a sample-sheet row, an identifier or an annotation. The same file is tested by many checks and some "
           "checks test whole tables, so the total is a measure of coverage, not a count of independent comparisons.", "",
           "## 4. Methodology", "",
           "1. Hashed both inputs and this script (SHA-256). The inputs were opened read-only.",
           "2. **Preflight.** The run stops with a clear error, and writes nothing, if the JSON is not a list of objects, a record "
           "lacks a required field or has the wrong structure, or the sample sheet lacks a column or has a row of the wrong width.",
           "3. Parsed the sample sheet (one row per file). `Case ID`, `Sample ID`, `Tissue Type`, `Tumor Descriptor`, "
           "`Specimen Type` and `Preservation Method` hold two comma-separated values, one per sample of the tumour-normal pair.",
           "4. Validated every aliquot barcode against the full pattern `TCGA-TSS-PART-##V-##A-PLATE-CENTER`. Patient = first 12 "
           "characters, sample type = characters 14-15, sample = first 16 characters. The audit supports tumour sample types 01 (Primary), 02 (Recurrent) and 06 (Metastatic), as defined in the DESCRIPTOR mapping; normal sample types are 10-19.",
           "5. Checked the callers named in each file's input file names against the expected four.",
           "6. Matched JSON to sheet by File ID, then compared names, types, patient, sample IDs, tissue type and tumour descriptor.",
           "7. Validated annotations (ID present, well-formed and unique; status; required fields; recognised entity_type; entity_id UUID on all three types; for all masked_somatic_mutation annotations, entity_id explicitly verified to equal the parent JSON record's file_id, while entity_submitter_id is checked only as a separate UUID; entity_id == case_id on case annotations; 20-char analyte barcode prefix matched to JSON aliquots; optional MSM case fields) before counting them.",
           "8. Mappings (sample to patient, sample to role, barcode to UUID) are built so that a conflict is flagged, never overwritten.",
           "9. Every failure is logged in `private/snv_discrepancies.csv` and nothing is corrected.", "",
           "## 5. Validation checks", "",
           md_table(["#", "Check", "Item", "On failure", "What it verifies", "Items tested", "Failures", "Result"], check_rows), "",
           "Not comparable between the two files:", "",
           f"- **MD5 checksums.** The sample sheet has no MD5 column, so 0 checksums could be compared between files. In the JSON, "
           f"checks {num['json_md5_format']} and {num['json_md5_unique']} verify that every MD5 is correctly formatted and that none is "
           "shared by two records. The checksums were **not recomputed**, because the mutation files were not downloaded.",
           f"- **File sizes.** The sample sheet has no size column, so 0 sizes could be compared. Check {num['json_size']} verifies only "
           "that each JSON size is a positive integer.",
           "- **Specimen Type and Preservation Method.** These two sample-sheet columns are checked for having two non-empty "
           f"comma-separated values (check {num['tsv_pair_fields']}), but are **not compared against the JSON**, as there are no "
           "corresponding fields being checked in the JSON metadata.",
           f"- Row order: the sample sheet order {'matches' if list(tsv) == list(jrec) else 'differs from'} the JSON order (informational).", "",
           "## 6. Counting units", "",
           "Counts in this report use four different units. Rows of a table are not additive unless stated.", "",
           md_table(["Unit", "Meaning"],
                    [("File", "One GDC record (one JSON record and one sample-sheet row). Each file is one tumour-normal pair."),
                     ("Aliquot", "One physical portion of material, identified by the full barcode (28 characters)."),
                     ("Sample", "The 16-character barcode prefix; several aliquots can share one sample (vial)."),
                     ("Patient", "The first 12 characters of the barcode; matches one case_id.")]), "",
           "## 7. Selection and counts", "", md_table(["Measure", "Count"], sel_rows), "",
           f"Each file holds exactly one tumour aliquot and one normal aliquot, so {len(files)} files give {n_tumour_aliquots} tumour-side "
           f"aliquots and {n_normal_aliquots} normal-side aliquots. The two counts differ because no tumour aliquot is in two files "
           f"(check {num['aliquot_single_file']}), whereas a patient with several files shares a normal. " + normal_note, "",
           f"Tumour aliquots are {n_tumour_aliquots} but tumour samples are {n_tumour_samples}: {shared_tumour_samples} tumour samples "
           f"appear in more than one file ({files_in_shared} files). Each such file has its own tumour aliquot, because no tumour aliquot is in "
           f"two files (check {num['aliquot_single_file']}). This is recorded, not treated as an error.", "",
           "Workflow (from the JSON):", "",
           md_table(["Workflow type", "Workflow version", "Files"], [(w, v, n) for (w, v), n in sorted(workflows.items(), key=str)]), "",
           f"### Callers (check {num['json_callers']})", "",
           f"Each output file merges calls from its input files. Required: exactly {', '.join(EXPECTED_CALLERS)}, once each. "
           "The input files are controlled-access and were not downloaded; only their names in the JSON were read.", "",
           md_table(["Caller", "Files containing it"], [(c, caller_files.get(c, 0)) for c in EXPECTED_CALLERS]), "",
           md_table(["Caller set found", "Files"], sorted(caller_sets.items())), "",
           "### Sample types and counting level", "",
           md_table(["Side", "Sample type", "Files", "Unique aliquots", "Unique samples", "Unique patients"], level_rows), "",
           "Unique patients in a row are not additive across rows: a patient can appear under more than one type.", "",
           "### Patients and repeated files", "",
           md_table(["Measure", "Patients"],
                    [("Patients with at least one 01 (primary) tumour file", has01),
                     ("Patients with only 06 (metastatic) tumour files", only06),
                     ("Patients with both 01 and 06 tumour files", both),
                     ("Patients with more than one file", multi_files),
                     ("Patients with more than one distinct tumour aliquot", multi_tumour_aliquot),
                     ("Patients with more than one distinct tumour sample (vial)", multi_tumour_sample),
                     ("Patients with more than one distinct normal aliquot", multi_normal)]), "",
           f"Files per patient: {dict(sorted(collections.Counter(files_per_patient.values()).items()))}. "
           f"Files whose tumour sample is FFPE-preserved (sample sheet): {ffpe_tumour}.", "",
           "## 8. GDC annotations (information only, nobody excluded)", "",
           "**Method.** Annotations are read from the `annotations` list of every JSON record. Before counting, each annotation is "
           f"checked for an ID, a well-formed UUID, uniqueness, an approved status and required fields (checks {num['ann_id_present']}-{num['ann_fields']}). Annotations are "
           "then grouped by category. Case-level annotations describe the patient, file-level ones describe the file, analyte-level "
           "ones describe the material. A patient is counted once per class however many annotations or files carry it.", "",
           f"Annotation records read: {ann_records:,}. With no annotation_id: {ann_no_id}. Repeated annotation_id: {ann_dup}. "
           f"Unique annotations analysed: {len(ann):,}. Statuses: {dict(status_counts)}.", "",
           md_table(["Level", "Category", "Classification", "Annotations"], [(a, b, c, n) for (a, b, c), n in sorted(cat_rows.items())]), "",
           md_table(["Annotation class", "Annotations", "Unique patients", "... of whom with a 01 tumour file"], ann_pat_rows), "",
           f"**Overlap.** {ann_note} Number of classes per patient: {dict(sorted(flag_combo.items()))}. "
           "The three class counts must therefore not be added.", "",
           f"**General annotations.** {general_file} file-level (masked_somatic_mutation) notifications, "
           f"{len(general_analyte)} analyte-level observations (on {len(general_analyte_pats)} patients), and "
           f"{sum(general_other_types.values())} other-type General annotations ({dict(general_other_types) if general_other_types else 'none'}). "
           f"Text (identifiers removed):", "",
           md_table(["Note", "Annotations"], [(t, n) for t, n in note_counts.most_common()]), "",
           f"**Files without annotation records.** A file is counted as having none when its JSON record has no `annotations` key or an "
           f"empty list. {files_without_ann} of {len(jrec)} files meet this; the other {len(jrec) - files_without_ann} each carry at least one "
           "annotation record. The file-level notification is itself an annotation record, so a file without records has no "
           "file-level notification either. Which files these are is in the `n_annotations` column of the private file-level CSV. "
           "Lack of a record here does not prove GDC holds no annotation.", "",
           "## 9. Limitations", "",
           "- MD5 and file size were not compared between the files, and MD5 values were not recomputed.",
           f"- The JSON has no project field; the project comes from the sample sheet `Project ID` column, which check {num['tsv_project']} tests in every row.",
           "- Annotations are those attached to these records; the absence of one does not prove none exists in GDC.",
           "- A patient with no file here has missing mutation data, not a wild-type result.",
           "- Caller coverage is judged from input file names; the input files themselves were not opened.",
           "- Clinical data, ER status and the other omics were not used, and no intersection was computed.",
           "- The audit describes the GDC release of the audit date.", ""]
    with open(out / "snv_audit_report.md", "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(rep))

    pub = ["# SNV/indel metadata audit: public summary (aggregate only)", "",
           "TCGA-BRCA, GDC Masked Somatic Mutation, WXS, open access. Metadata only: no mutation data downloaded. "
           "No patient was excluded or relabelled. This summary contains no patient-level identifiers.", ""] + head
    verdict_pub = verdict.replace("defined in section 5", "defined in the detailed audit report").replace("see section 3", "each check tests many items and the same file is tested by several checks")
    pub += ["", "## Consistency of the metadata JSON and the sample sheet", "", verdict_pub, "",
            "The statement applies to the defined validation checks and to the fields the two files share. It does not cover "
            "MD5 checksums or file sizes (JSON only), and the checksums were not recomputed.", "",
            md_table(["Measure", "Count"], sel_rows), "",
            "Files, aliquots, samples and patients are different counting units. Each file is one tumour-normal pair. "
            "Rows below are not additive.", "",
            "## Sample types", "",
            md_table(["Tumour sample type", "Files", "Unique patients"], [(r[1], r[2], r[5]) for r in level_rows if r[0] == "Tumour side"]), "",
            md_table(["Normal sample type", "Files", "Unique patients"], [(r[1], r[2], r[5]) for r in level_rows if r[0] == "Normal side"]), "",
            f"Patients with at least one 01 (primary) tumour file: {has01}. Patients with more than one file: {multi_files}.", "",
            "## Callers", "",
            f"Based on metadata input file names (MAF contents were not inspected), {len(jrec) - failed.get('json_callers', 0)} of {len(jrec)} files list exactly {', '.join(EXPECTED_CALLERS)}, once each.", "",
            "## GDC annotations (information only)", "",
            md_table(["Annotation class", "Unique patients"], [(a, c) for a, _, c, _ in ann_pat_rows]), "",
            f"{any_flag} unique patients carry at least one class; classes overlap. Annotations are not exclusion criteria.", "",
            "## Limitations", "",
            "- MD5 and file size exist only in the JSON, so they were not compared between files.",
            "- Project is taken from the sample sheet; the JSON has no project field.",
            "- Absence of a mutation file means missing data, not wild type.", ""]
    with open(out / "snv_audit_public_summary.md", "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(pub))
    print(verdict)
    print(f"Wrote outputs to {out}/ ({len(disc)} discrepancies).")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("metadata_json")
    ap.add_argument("sample_sheet")
    ap.add_argument("outdir", nargs="?", default="snv_audit_output")
    ap.add_argument("--audit-date", default=datetime.date.today().isoformat())
    args = ap.parse_args()
    stage = "loading inputs"
    try:
        records = load_json(args.metadata_json)
        lines = load_tsv(args.sample_sheet)
        stage = "preflight validation"
        preflight_json(records)
        header, tsv_rows = preflight_tsv(lines)
        stage = "writing outputs"
        out = Path(args.outdir)
        (out / "private").mkdir(parents=True, exist_ok=True)
        stage = "auditing"
        audit(records, header, tsv_rows, args, args.metadata_json, args.sample_sheet, out)
    except AuditError as exc:
        sys.stderr.write(f"AUDIT STOPPED: {exc}\n")
        return 2
    except Exception as exc:    # never leave a bare traceback for the user to interpret
        sys.stderr.write(f"UNEXPECTED ERROR while {stage}: {type(exc).__name__}: {exc}\n"
                         "Outputs from this run must not be trusted.\n")
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main())
