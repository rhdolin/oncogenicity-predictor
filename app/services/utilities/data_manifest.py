"""Helpers shared by the curated-data snapshot utilities.

Every curated data source keeps a machine-readable manifest next to its data
(``<file>.manifest.json``) recording where the data came from, when it was
snapshotted, the source's own version where one exists, and a checksum. The
service reads these manifests to report snapshot dates.

Writers only touch a data file (and its manifest) when the content actually
changed. A refresh that downloads identical data therefore leaves the working
tree unchanged, so the scheduled refresh job can tell "nothing new" from "new
data to review".
"""

from __future__ import annotations

import csv
import datetime as _dt
import gzip
import hashlib
import io
import json
from pathlib import Path
from typing import Any, Iterable


def today_iso() -> str:
    return _dt.date.today().isoformat()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def write_bytes_if_changed(path: Path, data: bytes) -> bool:
    """Write ``data`` to ``path`` unless the file already has identical bytes.

    Returns True when the file was created or changed.
    """
    if path.exists() and path.read_bytes() == data:
        return False
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    return True


def gzip_bytes(data: bytes) -> bytes:
    """Gzip ``data`` deterministically (no file name or timestamp in the header).

    Identical input always produces identical output, so unchanged data never
    shows up as a diff.
    """
    buffer = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buffer, mtime=0, compresslevel=9) as handle:
        handle.write(data)
    return buffer.getvalue()


def manifest_path_for(data_path: Path) -> Path:
    return data_path.with_name(f"{data_path.name}.manifest.json")


def read_manifest(path: Path) -> dict[str, Any] | None:
    if not path.exists():
        return None
    return json.loads(path.read_text(encoding="utf-8"))


def write_manifest(path: Path, manifest: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


# --- Sanity gate --------------------------------------------------------------
#
# Downloaders validate new data before writing it, so an unannounced upstream
# format change becomes a visible failure (old data kept, source marked failed)
# rather than a quiet loss of evidence.

MAX_ROW_DROP_FRACTION = 0.20


class DataValidationError(ValueError):
    """Raised when downloaded data fails the sanity gate; nothing is written."""


def check_required_columns(columns: Iterable[str] | None, required: Iterable[str], what: str) -> None:
    present = set(columns or [])
    missing = [column for column in required if column not in present]
    if missing:
        raise DataValidationError(f"{what}: missing expected column(s) {missing}; upstream format may have changed")


def check_row_count(new_count: int, previous_count: int | None, what: str) -> None:
    """Refuse an empty result, or a drop of more than MAX_ROW_DROP_FRACTION versus the previous snapshot."""
    if new_count == 0:
        raise DataValidationError(f"{what}: no rows; upstream data or format may have changed")
    if previous_count and new_count < previous_count * (1 - MAX_ROW_DROP_FRACTION):
        raise DataValidationError(
            f"{what}: {new_count} rows versus {previous_count} in the previous snapshot "
            f"(more than {MAX_ROW_DROP_FRACTION:.0%} fewer); upstream data or format may have changed"
        )


def count_csv_rows(path: Path, delimiter: str = ",") -> int | None:
    """Data rows in an existing CSV/TSV (plain or .gz), or None if the file does not exist."""
    if not path.exists():
        return None
    data = path.read_bytes()
    if path.suffix == ".gz":
        data = gzip.decompress(data)
    return max(sum(1 for _ in csv_reader(data, delimiter)) - 1, 0)


def csv_reader(data: bytes, delimiter: str = ","):
    return csv.reader(io.StringIO(data.decode("utf-8-sig")), delimiter=delimiter)
