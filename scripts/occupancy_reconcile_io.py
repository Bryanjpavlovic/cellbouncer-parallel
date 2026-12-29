"""Stream reconciliation cell tables in their original TSV schema and capture order."""
import csv
import gzip
import os
import shutil
from contextlib import contextmanager
from pathlib import Path

from identity_reconciliation_common import clean, format_value, open_text


def protect_ledger_scope(path, selected_libraries):
    """Check the library column of existing decisions before any subset overwrite."""
    path = Path(path)
    if not path.is_file():
        return
    with open_text(str(path)) as source:
        reader = csv.reader(source, delimiter="\t")
        header = next(reader, [])
        if not header:
            return
        if header.count("library") != 1:
            raise ValueError(f"Cannot establish library scope of {path}: invalid library column")
        column = header.index("library")
        for row in reader:
            if not row:
                continue
            if len(row) <= column:
                raise ValueError(f"Cannot establish library scope of {path} at line {reader.line_num}")
            library = clean(row[column])
            if library and library not in selected_libraries:
                raise ValueError(
                    f"Refusing subset overwrite of {path}: existing {library} is outside the selection. "
                    "Use an isolated output root or select all existing libraries.")


@contextmanager
def _gzip_output(path, mode):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    try:
        kwargs = {"newline": ""} if mode == "wt" else {}
        with gzip.open(temp, mode, compresslevel=1, **kwargs) as target:
            yield target
        os.replace(temp, path)
    finally:
        temp.unlink(missing_ok=True)


def _write_reconciled_cells(path, rows, fields):
    with _gzip_output(path, "wt") as target:
        writer = csv.writer(target, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        for row in rows:
            writer.writerow([format_value(row.get(field)) for field in fields])


def _merge_reconciled_ledgers(path, library_paths, fields):
    """Copy validated capture tables in order into one standard gzip stream."""
    header = ("\t".join(fields) + "\n").encode("ascii")
    with _gzip_output(path, "wb") as target:
        target.write(header)
        for source_path in library_paths:
            with gzip.open(source_path, "rb") as source:
                if source.readline() != header:
                    raise ValueError(f"Unexpected reconciliation table header in {source_path}")
                shutil.copyfileobj(source, target, length=1024 * 1024)
