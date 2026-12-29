"""Locate the capture workbook used to build this run's identity metadata."""
import json
import re
from pathlib import Path

from identity_reconciliation_common import sha256_file


def resolve_culture_workbook(metadata_root, configured_workbook=None):
    """Return (verified workbook path, status), or (None, reason) for unavailable inputs."""
    manifest = Path(metadata_root) / "metadata_manifest.json"
    try:
        provenance = json.loads(manifest.read_text(encoding="utf-8"))
    except FileNotFoundError:
        return None, "METADATA_MANIFEST_MISSING"
    except (OSError, UnicodeError, ValueError):
        return None, "METADATA_MANIFEST_UNREADABLE"

    if not isinstance(provenance, dict):
        return None, "METADATA_MANIFEST_INVALID"
    expected = provenance.get("workbook_sha256")
    if not isinstance(expected, str) or not re.fullmatch(r"[0-9a-fA-F]{64}", expected):
        return None, "WORKBOOK_SHA256_UNAVAILABLE"

    recorded = provenance.get("workbook")
    candidates = []
    if isinstance(recorded, str) and Path(recorded).is_absolute():
        candidates.append((Path(recorded), "VERIFIED_RECORDED_WORKBOOK"))
    if configured_workbook:
        configured = Path(configured_workbook)
        if not candidates or configured != candidates[0][0]:
            candidates.append((configured, "VERIFIED_RELOCATED_WORKBOOK"))

    status = "WORKBOOK_UNAVAILABLE"
    for path, success_status in candidates:
        try:
            if path.is_file():
                if sha256_file(path) == expected.lower():
                    return path, success_status
                status = "WORKBOOK_SHA256_MISMATCH"
        except (OSError, ValueError):
            continue
    return None, status
