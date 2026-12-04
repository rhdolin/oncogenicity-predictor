"""Download and read the OncoKB Cancer Gene List.

The OncoKB Cancer Gene List is the source of gene roles (oncogene, tumor
suppressor, or both) for v2 (docs/v2-design.md section 5.1). It also defines
the gene scope of other curated data: the ClinMAVE panel, the ClinGen OM1
builder run, and the cBioPortal hotspot supplement.

The file is stored unmodified as ``data/OncoKB_CancerGeneList.tsv`` (the same
name the MTB app uses), with ``data/OncoKB_CancerGeneList.tsv.manifest.json``
recording the source URL, download date, OncoKB data version, and checksum.
OncoKB has granted permission to use the list.

Usage:

    python -m app.services.utilities.oncokb_gene_list
"""

from __future__ import annotations

import argparse
import csv
import json
import ssl
import urllib.request
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

from app.services.utilities.data_manifest import (
    check_required_columns,
    check_row_count,
    csv_reader,
    manifest_path_for,
    sha256_bytes,
    today_iso,
    write_bytes_if_changed,
    write_manifest,
)


ONCOKB_GENE_LIST_URL = "https://www.oncokb.org/api/v1/utils/cancerGeneList.txt"
ONCOKB_INFO_URL = "https://www.oncokb.org/api/v1/info"
DEFAULT_TIMEOUT_SECONDS = 60

REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_GENE_LIST_PATH = REPO_ROOT / "data" / "OncoKB_CancerGeneList.tsv"

GENE_TYPE_ONCOGENE = "ONCOGENE"
GENE_TYPE_TSG = "TSG"
GENE_TYPE_BOTH = "ONCOGENE_AND_TSG"
ROLE_GENE_TYPES = frozenset({GENE_TYPE_ONCOGENE, GENE_TYPE_TSG, GENE_TYPE_BOTH})
REQUIRED_COLUMNS = ("Hugo Symbol", "Entrez Gene ID", "Gene Type")


@dataclass(frozen=True, slots=True)
class OncoKbGene:
    symbol: str
    entrez_gene_id: int | None
    gene_type: str


def read_gene_list(path: Path = DEFAULT_GENE_LIST_PATH) -> list[OncoKbGene]:
    genes: list[OncoKbGene] = []
    with path.open(newline="", encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            symbol = (row.get("Hugo Symbol") or "").strip()
            if not symbol:
                continue
            entrez = (row.get("Entrez Gene ID") or "").strip()
            genes.append(
                OncoKbGene(
                    symbol=symbol,
                    entrez_gene_id=int(entrez) if entrez.isdigit() else None,
                    gene_type=(row.get("Gene Type") or "").strip().upper(),
                )
            )
    return genes


def read_role_genes(path: Path = DEFAULT_GENE_LIST_PATH) -> list[OncoKbGene]:
    """Genes whose Gene Type is ONCOGENE, TSG, or ONCOGENE_AND_TSG."""
    return [gene for gene in read_gene_list(path) if gene.gene_type in ROLE_GENE_TYPES]


def read_role_gene_symbols(path: Path = DEFAULT_GENE_LIST_PATH) -> list[str]:
    return sorted({gene.symbol for gene in read_role_genes(path)})


def _get(url: str, timeout_seconds: int) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "oncogenicity-predictor-data-refresh"})
    with urllib.request.urlopen(
        request, timeout=timeout_seconds, context=ssl.create_default_context()
    ) as response:
        return response.read()


def download(path: Path = DEFAULT_GENE_LIST_PATH, timeout_seconds: int = DEFAULT_TIMEOUT_SECONDS) -> bool:
    """Download the list; rewrite the file and manifest only if the content changed."""
    data = _get(ONCOKB_GENE_LIST_URL, timeout_seconds)
    validate_gene_list(data, path)

    changed = write_bytes_if_changed(path, data)
    if not changed:
        return False

    info = json.loads(_get(ONCOKB_INFO_URL, timeout_seconds))
    data_version = info.get("dataVersion") or {}
    genes = read_gene_list(path)
    write_manifest(
        manifest_path_for(path),
        {
            "source": "OncoKB Cancer Gene List",
            "sourceUrl": ONCOKB_GENE_LIST_URL,
            "snapshotDate": today_iso(),
            "sourceVersion": data_version.get("version", ""),
            "sourceVersionDate": data_version.get("date", ""),
            "sha256": sha256_bytes(data),
            "rows": len(genes),
            "geneTypeCounts": dict(sorted(Counter(gene.gene_type or "(blank)" for gene in genes).items())),
            "notes": "Stored unmodified. Used with permission from OncoKB. Design: docs/v2-design.md section 5.1.",
        },
    )
    return True


def validate_gene_list(data: bytes, previous_path: Path) -> None:
    """Sanity gate: expected columns, and no sharp drop in genes or role genes versus the previous file."""
    rows = list(csv_reader(data, delimiter="\t"))
    header = rows[0] if rows else []
    check_required_columns(header, REQUIRED_COLUMNS, "OncoKB Cancer Gene List")
    type_index = header.index("Gene Type")
    body = [row for row in rows[1:] if row and row[0].strip()]
    role_count = sum(1 for row in body if len(row) > type_index and row[type_index].strip().upper() in ROLE_GENE_TYPES)
    previous = read_gene_list(previous_path) if previous_path.exists() else []
    check_row_count(len(body), len(previous) or None, "OncoKB Cancer Gene List genes")
    previous_roles = sum(1 for gene in previous if gene.gene_type in ROLE_GENE_TYPES)
    check_row_count(role_count, previous_roles or None, "OncoKB Cancer Gene List role genes")


def parse_args(argv: Iterable[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Download the OncoKB Cancer Gene List.")
    parser.add_argument("--out", type=Path, default=DEFAULT_GENE_LIST_PATH)
    parser.add_argument("--timeout-seconds", type=int, default=DEFAULT_TIMEOUT_SECONDS)
    return parser.parse_args(list(argv) if argv is not None else None)


def main(argv: Iterable[str] | None = None) -> int:
    args = parse_args(argv)
    changed = download(args.out, args.timeout_seconds)
    print(f"OncoKB Cancer Gene List: {'updated' if changed else 'unchanged'} ({args.out})")
    return 0


if __name__ == "__main__":  # pragma: no cover - CLI entrypoint
    raise SystemExit(main())
