"""Snapshot dates of the curated data sources used at prediction time.

Refreshing curated data can change scores without any code change, so every
result records which data snapshot it was computed from (docs/v2-design.md
section 4). Each source's manifest (see ``app/services/utilities/data_manifest.py``)
holds its snapshot date and, where one exists, the source's own version.

- ``get_data_snapshots()`` reports every runtime source (used by ``GET /health``)
- ``attach_data_snapshots()`` adds a ``dataSnapshots`` entry to an evidence
  lane's ``matchedData`` for the sources that lane consulted
"""

from __future__ import annotations

import csv
import json
from functools import lru_cache
from pathlib import Path
from typing import Any

from app.models.prediction import EvidenceResult


REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = REPO_ROOT / "data"

# Runtime sources and their manifests.
SOURCE_MANIFESTS: dict[str, Path] = {
    "cancerHotspots": DATA_DIR / "hotspots_v2.xlsx.manifest.json",
    "civicAssertions": DATA_DIR / "civic" / "oncogenicity_assertions.tsv.manifest.json",
    "clinmave": DATA_DIR / "clinmave" / "download-manifest.csv",
    "geneRoles": DATA_DIR / "OncoKB_CancerGeneList.tsv.manifest.json",
    "hotspotSupplement": DATA_DIR / "hotspots_supplement.csv.manifest.json",
    "nonCodingHotspots": DATA_DIR / "noncoding_hotspots.csv.manifest.json",
    "om1Domains": DATA_DIR / "om1_clingen_domains_seed.csv.manifest.json",
    "op2Rules": DATA_DIR / "op2_rules.csv.manifest.json",
}

# Which sources each evidence lane consults.
LANE_SOURCES: dict[str, tuple[str, ...]] = {
    "hotspots": ("cancerHotspots", "hotspotSupplement", "nonCodingHotspots"),
    "predictive": ("geneRoles", "civicAssertions"),
    "om1": ("om1Domains",),
    "op2": ("op2Rules",),
    "functional": ("clinmave", "geneRoles"),
}


def _read_json_manifest(path: Path) -> dict[str, Any]:
    manifest = json.loads(path.read_text(encoding="utf-8"))
    snapshot = {"source": manifest.get("source", ""), "snapshotDate": manifest.get("snapshotDate", "")}
    if manifest.get("sourceVersion"):
        snapshot["sourceVersion"] = manifest["sourceVersion"]
    return snapshot


def _read_clinmave_manifest(path: Path) -> dict[str, Any]:
    with path.open(newline="", encoding="utf-8") as handle:
        dates = sorted({row["snapshotDate"] for row in csv.DictReader(handle) if row.get("snapshotDate")})
    snapshot: dict[str, Any] = {"source": "ClinMAVE", "snapshotDate": dates[-1] if dates else ""}
    if len(dates) > 1:
        snapshot["earliestSnapshotDate"] = dates[0]
    return snapshot


@lru_cache(maxsize=1)
def get_data_snapshots() -> dict[str, dict[str, Any]]:
    """Snapshot date (and version, where known) of each runtime data source.

    A missing or unreadable manifest is reported as an empty snapshot date
    rather than failing the request.
    """
    snapshots: dict[str, dict[str, Any]] = {}
    for key, path in SOURCE_MANIFESTS.items():
        try:
            if path.suffix == ".csv":
                snapshots[key] = _read_clinmave_manifest(path)
            else:
                snapshots[key] = _read_json_manifest(path)
        except (OSError, ValueError, KeyError):
            snapshots[key] = {"source": key, "snapshotDate": ""}
    return snapshots


def attach_data_snapshots(lane: str, evidence: EvidenceResult) -> EvidenceResult:
    """Add ``matchedData.dataSnapshots`` for the sources the lane consulted.

    Lanes without matchedData (e.g. annotation failed before any lookup) are
    left unchanged.
    """
    sources = LANE_SOURCES.get(lane)
    if not sources or evidence.matchedData is None:
        return evidence
    snapshots = get_data_snapshots()
    evidence.matchedData["dataSnapshots"] = {key: snapshots[key] for key in sources}
    return evidence
