"""Same-capture allocations for interpreting diploid singlets in fusion experiments.

A recorded input establishes a possible source of a donor in this capture.
Barcode-level occupancy, ploidy, and origin require independent observations.
"""
import re
from collections import defaultdict
from pathlib import Path

from identity_reconciliation_common import canonical_genotype, canonical_uid_set, clean


def _capture(value):
    token = clean(value)
    match = re.fullmatch(r"(?:Tet_2025_Multiome-RNA_|lib)?([1-9]\d*)", token, re.I)
    return "lib" + match.group(1) if match else ""


def _rows(sheet, required):
    values = sheet.values
    columns = next(values, ())
    missing = set(required) - set(columns)
    if missing:
        raise ValueError(f"{sheet.title} lacks columns {', '.join(sorted(missing))}")
    for number, values_row in enumerate(values, start=2):
        if any(v is not None for v in values_row):
            yield number, dict(zip(columns, values_row))


class CultureContext:
    def __init__(self, source=""):
        self.source = source
        self.problem = ""
        self.captures = set()
        self._unresolved = defaultdict(int)
        self._records = defaultdict(list)

    def donors(self, library):
        """Return planned donors from named allocations, including unobserved donors."""
        lib = _capture(library)
        return sorted(donor for local, donor in self._records if local == lib)

    def records(self, library, donor):
        """Return individual capture allocation rows that name this donor or a parental line."""
        return tuple(self._records.get((_capture(library), clean(donor)), ()))

    def lookup(self, library, donor):
        lib = _capture(library)
        records = self.records(lib, donor)
        explicit = [r for r in records if r["input_type"] == "EXPLICIT_DIPLOID"]
        fusions = [r for r in records if r["input_type"] == "FUSION_CULTURE"]
        unresolved = self._unresolved.get(lib, 0)
        status = "AVAILABLE"
        if self.problem:
            status = "UNAVAILABLE"
        elif lib not in self.captures:
            status = "CAPTURE_NOT_RECORDED"
        elif unresolved:
            status = "PARTIAL"
        if explicit and fusions:
            origin = "BOTH_EXPLICIT_AND_FUSION_PARENT"
        elif explicit:
            origin = "EXPLICIT_DIPLOID_INPUT"
        elif fusions:
            origin = "FUSION_PARENT_INPUT"
        elif status == "AVAILABLE":
            origin = "NO_MATCHING_CAPTURE_INPUT_RECORDED"
        else:
            origin = "UNKNOWN"
        # A single fusion UID may contribute under multiple culture conditions.
        cultures = {(r["uid"], r["diff_batch"], r["seed_batch"], r["cid_order"],
                     r["patterning"], r["sample_instance_id"]) for r in fusions}
        return {
            "culture_metadata_status": status,
            "culture_origin_context": origin,
            "explicit_diploid_input_recorded": bool(explicit),
            "fusion_parent_input_recorded": bool(fusions),
            "explicit_diploid_input_uids": canonical_uid_set(r["uid"] for r in explicit),
            "compatible_fusion_uids": canonical_uid_set(r["uid"] for r in fusions),
            "compatible_fusion_culture_count": len(cultures),
            "unresolved_capture_inputs": unresolved,
        }


def _load(book, context, selected):
    curated = "Current_Roster" in book.sheetnames
    capture_sheet, catalog_sheet = (("Current_Roster", "Line_Catalog") if curated else
                                    ("Multiome3Prime10X", "2025_LineMeta"))
    if capture_sheet not in book or catalog_sheet not in book:
        raise ValueError("Workbook lacks a capture allocation sheet and a UID line catalog")
    uid_lines = defaultdict(set)
    for _, row in _rows(book[catalog_sheet], ["UID", "WGS_Key", "Tet.Class", "DenotionR1"]):
        uid = clean(row["UID"])
        if uid:
            uid_lines[uid].add((canonical_genotype(row["WGS_Key"]), clean(row["Tet.Class"]).lower(),
                                clean(row["DenotionR1"]).lower()))
    destination, condition = (("Terminal_destination", "Treatment_patterning_raw") if curated else
                              ("CatCoreSampleName", "Treatment_Patterning"))
    denotion, tet_class = (("DenotionR1_raw", "Tet_class_raw") if curated else ("DenotionR1", "Tet.Class"))
    columns = [destination, "UID", denotion, tet_class]
    if curated:
        columns.extend(["Assay", "Contribution_role", "Lineage_status", "Contribution_status"])
    for line_number, row in _rows(book[capture_sheet], columns):
        lib = _capture(row[destination])
        if not lib or (selected is not None and lib not in selected):
            continue
        if curated and clean(row["Assay"]) != "Multiome shared capture":
            continue
        context.captures.add(lib)
        if curated:
            eligible = (clean(row["Contribution_role"]) == "Primary expected source contribution" and
                        clean(row["Lineage_status"]).lower() in {"supported inference", "partially reconstructed"})
            if not eligible:
                context._unresolved[lib] += 1
                continue
        else:
            lane = clean(row.get("TotalLaneNumber"))
            atac = clean(row.get("ATAC_Name"))
            expected_atac = clean(row[destination]).replace("Multiome-RNA_", "Multiome-ATAC_")
            if (lane and _capture(lane) != lib) or (atac and atac != expected_atac):
                context._unresolved[lib] += 1
                continue
            # These annotations document extra material without identifying its source.
            note = clean(row.get("Note")).lower()
            if "organoidsmixedin" in note or "organoid+largedish" in note:
                context._unresolved[lib] += 1
        uid = clean(row["UID"])
        candidates = uid_lines.get(uid, ())
        if len(candidates) != 1:
            context._unresolved[lib] += 1
            continue
        genotype, catalog_class, catalog_denotion = next(iter(candidates))
        raw_class, raw_denotion = clean(row[tet_class]).lower(), clean(row[denotion]).lower()
        donors = genotype.split("+") if genotype else []
        if (raw_class != catalog_class or (raw_denotion and catalog_denotion != raw_denotion)
                or not ((raw_class == "diploid" and len(donors) == 1) or
                        (raw_class in {"auto", "allo"} and len(donors) == 2))):
            context._unresolved[lib] += 1
            continue
        record = {
            "library": lib, "destination": clean(row[destination]), "uid": uid,
            "input_type": "EXPLICIT_DIPLOID" if raw_class == "diploid" else "FUSION_CULTURE",
            "genotype": genotype, "line": clean(row.get("Line_raw" if curated else "Line")),
            "denotion_r1": clean(row[denotion]),
            "diff_batch": clean(row.get("Original_DiffBatch" if curated else "DiffBatch")),
            "seed_batch": clean(row.get("Original_SeedBatch" if curated else "SeedBatch")),
            "fusion_batch": clean(row.get("Original_FzBatch" if curated else "FzBatch")),
            "cid_order": clean(row.get("CIDOrder_metadata_only" if curated else "CIDOrder")),
            "patterning": clean(row.get(condition)),
            "note": clean(row.get("Roster_note_raw" if curated else "Note")),
            "source_workbook": context.source, "source_sheet": capture_sheet, "source_row": line_number,
            "sample_instance_id": clean(row.get("Sample_instance_ID")),
            "contribution_id": clean(row.get("Contribution_ID")),
            "source_status": clean(row.get("Contribution_status")) if curated else "capture allocation",
        }
        for donor in set(donors):
            context._records[lib, donor].append(record)


def load_culture_context(workbook=None, libraries=None):
    """Read the capture worksheet once. Missing metadata leaves origin unavailable."""
    context = CultureContext(str(workbook) if workbook else "")
    if not workbook or not Path(workbook).is_file():
        context.problem = "Capture allocation workbook unavailable"
        return context
    from zipfile import BadZipFile

    try:
        from openpyxl import load_workbook
        from openpyxl.utils.exceptions import InvalidFileException
    except ImportError:
        context.problem = "openpyxl unavailable"
        return context
    if isinstance(libraries, (int, str)):
        libraries = [libraries]
    selected = None if libraries is None else {_capture(lib) for lib in libraries}
    try:
        book = load_workbook(workbook, data_only=True, read_only=True)
        try:
            _load(book, context, selected)
        finally:
            book.close()
    except (OSError, BadZipFile, InvalidFileException, ValueError, KeyError) as error:
        # A damaged workbook must never return the subset read before failure.
        context = CultureContext(str(workbook))
        context.problem = str(error)
    return context
