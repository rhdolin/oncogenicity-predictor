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

import datetime as _dt
import gzip
import hashlib
import io
import json
from pathlib import Path
from typing import Any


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
