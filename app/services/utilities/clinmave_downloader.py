"""Download and refresh locally cached ClinMAVE data files.

This utility exists because ClinMAVE does not expose a simple bulk data archive
for all per-gene variant exports. Gene-level variant CSVs are generated through an
asynchronous task API behind the Download page. This module reproduces that
browser workflow so the repository can refresh its ClinMAVE cache without
manual clicking.

Panel rule (docs/v2-design.md section 5.2): every ClinMAVE gene that has an
OncoKB Cancer Gene List role (``ONCOGENE``, ``TSG``, or ``ONCOGENE_AND_TSG``).
With no ``--gene`` / ``--genes-file`` arguments the downloader applies this
rule, using ``data/OncoKB_CancerGeneList.tsv``.

What it writes to ``data/clinmave/``:

- ``variants.<GENE>.csv.gz``: one gzip-compressed per-gene export per panel gene.
  Compression is deterministic, and a file is only rewritten when its content
  changed, so a refresh with no new data leaves the directory unchanged.
- ``download-manifest.csv``: one row per gene with compressed size, SHA-256 of the
  uncompressed CSV, the date that content was first downloaded (snapshot date),
  and status.
- ``SOURCE.md``: provenance for the panel (rule, OncoKB version used, gene count,
  snapshot dates) plus the list of PubMed IDs present in the snapshot. Regenerated
  on every full-panel run. Diff that list after a refresh: a new publication needs
  a judgement about what its results may be used for, as rows in
  ``data/clinmave_assay_scope.csv``.

On a full-panel run, files for genes that are no longer in the panel are removed.

The per-gene download flow is:

1. Query ``/clinmave/api/select/genes`` for the genes ClinMAVE covers. Requested
   genes that ClinMAVE does not cover are reported and skipped (an export for
   them would never complete).
2. Start an export job via ``/clinmave/api/download?geneName=<GENE>``.
3. Poll ``/clinmave/api/download/progress`` until the task reaches 100%.
4. Fetch the generated CSV from ``/clinmave/api/download/file``.

This module intentionally uses only the Python standard library so it remains
usable in minimal environments. If ClinMAVE changes or disappears, this file
preserves the last known working integration path and makes that breakage
explicit.

Usage examples:

    python -m app.services.utilities.clinmave_downloader
    python -m app.services.utilities.clinmave_downloader --gene BRAF --gene TP53
    python -m app.services.utilities.clinmave_downloader --skip-existing
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import ssl
import sys
import time
import urllib.parse
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable

from app.services.utilities.data_manifest import (
    DataValidationError,
    check_required_columns,
    check_row_count,
    count_csv_rows,
    csv_reader,
    gzip_bytes,
    read_manifest,
    manifest_path_for,
    sha256_bytes,
    today_iso,
    write_bytes_if_changed,
)
from app.services.utilities.oncokb_gene_list import (
    DEFAULT_GENE_LIST_PATH as DEFAULT_ONCOKB_PATH,
    read_role_genes,
)


CLINMAVE_BASE_URL = "https://ngdc.cncb.ac.cn/clinmave"
CLINMAVE_API_BASE_URL = f"{CLINMAVE_BASE_URL}/api"
DEFAULT_TIMEOUT_SECONDS = 120
GENE_POLL_INTERVAL_SECONDS = 1.0

REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUTPUT_DIR = REPO_ROOT / "data" / "clinmave"
MANIFEST_FILENAME = "download-manifest.csv"
SOURCE_FILENAME = "SOURCE.md"
MANIFEST_FIELDS = ["gene", "filename", "bytes", "sha256", "snapshotDate", "status"]

STATUS_OK = "ok"
# Columns the functional lane reads (the identifier is the first column).
REQUIRED_COLUMNS = ("Identifier", "Gene name", "Functional classification", "Dataset ID")
STATUS_NOT_IN_CLINMAVE = "not_in_clinmave"


def gene_filename(gene: str) -> str:
    return f"variants.{gene}.csv.gz"


@dataclass(slots=True)
class DownloadResult:
    gene: str
    filename: str
    bytes_written: int
    status: str
    sha256: str = ""
    snapshot_date: str = ""
    changed: bool = False


class ClinMaveClient:
    def __init__(self, timeout_seconds: int = DEFAULT_TIMEOUT_SECONDS) -> None:
        self.timeout_seconds = timeout_seconds
        self.ssl_context = ssl.create_default_context()
        self.headers = {"User-Agent": "Mozilla/5.0"}

    def _request(self, url: str, params: dict[str, Any] | None = None) -> bytes:
        if params:
            query = urllib.parse.urlencode(params, doseq=True)
            url = f"{url}?{query}"
        request = urllib.request.Request(url, headers=self.headers)
        with urllib.request.urlopen(
            request,
            timeout=self.timeout_seconds,
            context=self.ssl_context,
        ) as response:
            return response.read()

    def get_text(self, url: str, params: dict[str, Any] | None = None) -> str:
        return self._request(url, params).decode("utf-8", "ignore")

    def get_json(self, url: str, params: dict[str, Any] | None = None) -> Any:
        return json.loads(self.get_text(url, params))

    def fetch_clinmave_genes(self) -> set[str]:
        """All gene symbols ClinMAVE covers (the gene autocomplete with an empty query)."""
        payload = self.get_json(f"{CLINMAVE_API_BASE_URL}/select/genes", {"geneName": ""})
        if isinstance(payload, dict) and isinstance(payload.get("data"), list):
            payload = payload["data"]
        if not isinstance(payload, list):
            raise ValueError("Unexpected ClinMAVE gene list response shape")
        genes: set[str] = set()
        for option in payload:
            value = option.get("value") if isinstance(option, dict) else option
            if isinstance(value, str) and value.strip():
                genes.add(value.strip().upper())
        if not genes:
            raise ValueError("ClinMAVE returned an empty gene list")
        return genes

    def start_gene_download(self, gene_name: str) -> str:
        task_id = self.get_text(
            f"{CLINMAVE_API_BASE_URL}/download",
            {"geneName": gene_name},
        ).strip().strip('"')
        if not task_id:
            raise ValueError(f"Failed to start ClinMAVE download for {gene_name}")
        return task_id

    def wait_for_download(self, task_id: str) -> None:
        for _ in range(self.timeout_seconds):
            payload = self.get_json(
                f"{CLINMAVE_API_BASE_URL}/download/progress",
                {"taskId": task_id},
            )
            progress = payload
            if isinstance(payload, dict):
                progress = payload.get("progress", payload.get("data", payload))
            if float(progress) >= 100:
                return
            time.sleep(GENE_POLL_INTERVAL_SECONDS)
        raise TimeoutError(f"Timed out waiting for ClinMAVE task {task_id}")

    def fetch_gene_csv(self, gene_name: str) -> bytes:
        task_id = self.start_gene_download(gene_name)
        self.wait_for_download(task_id)
        data = self._request(f"{CLINMAVE_API_BASE_URL}/download/file", {"taskId": task_id})
        if not data.strip():
            raise ValueError(f"Empty ClinMAVE export for {gene_name}")
        return data


def parse_args(argv: Iterable[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Download ClinMAVE per-gene variant exports (default: the OncoKB-role panel).",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help=f"Output directory. Defaults to {DEFAULT_OUTPUT_DIR}.",
    )
    parser.add_argument(
        "--gene",
        action="append",
        dest="genes",
        default=[],
        help="Gene symbol to download. Repeat to download multiple genes. Overrides the panel rule.",
    )
    parser.add_argument(
        "--genes-file",
        type=Path,
        default=None,
        help="Optional file with one gene symbol per line. Overrides the panel rule.",
    )
    parser.add_argument(
        "--oncokb-file",
        type=Path,
        default=DEFAULT_ONCOKB_PATH,
        help=f"OncoKB Cancer Gene List used for the panel rule. Defaults to {DEFAULT_ONCOKB_PATH}.",
    )
    parser.add_argument(
        "--skip-existing",
        action="store_true",
        help="Skip genes whose file already exists in the output directory.",
    )
    parser.add_argument(
        "--retries",
        type=int,
        default=2,
        help="Retries per gene after the initial attempt. Defaults to 2.",
    )
    parser.add_argument(
        "--timeout-seconds",
        type=int,
        default=DEFAULT_TIMEOUT_SECONDS,
        help=f"HTTP timeout and task wait budget per request. Defaults to {DEFAULT_TIMEOUT_SECONDS}.",
    )
    return parser.parse_args(list(argv) if argv is not None else None)


def read_gene_file(path: Path) -> list[str]:
    return [line.strip() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def requested_genes(args: argparse.Namespace) -> list[str]:
    genes = [gene.strip().upper() for gene in args.genes if gene and gene.strip()]
    if args.genes_file:
        genes.extend(gene.upper() for gene in read_gene_file(args.genes_file))
    return sorted(set(genes))


def panel_genes(clinmave_genes: set[str], oncokb_path: Path) -> list[str]:
    """Panel rule: ClinMAVE genes with an OncoKB oncogene / TSG / both role."""
    role_genes = {gene.symbol.upper() for gene in read_role_genes(oncokb_path)}
    return sorted(clinmave_genes & role_genes)


def read_manifest_rows(path: Path) -> dict[str, dict[str, str]]:
    if not path.exists():
        return {}
    with path.open(newline="", encoding="utf-8") as handle:
        return {row["gene"]: row for row in csv.DictReader(handle) if row.get("gene")}


def download_gene_with_retries(
    client: ClinMaveClient,
    gene: str,
    output_dir: Path,
    skip_existing: bool,
    retries: int,
    previous: dict[str, str] | None,
    snapshot_date: str,
) -> DownloadResult:
    filename = gene_filename(gene)
    destination = output_dir / filename
    if skip_existing and destination.exists():
        return _result_from_existing(gene, destination, previous, snapshot_date)

    attempts = retries + 1
    last_error: Exception | None = None
    for attempt in range(1, attempts + 1):
        try:
            data = client.fetch_gene_csv(gene)
            break
        except Exception as exc:  # pragma: no cover - network variability
            last_error = exc
            print(f"attempt {attempt}/{attempts} failed for {gene}: {exc}", file=sys.stderr)
            if attempt < attempts:
                time.sleep(GENE_POLL_INTERVAL_SECONDS)
    else:
        return DownloadResult(gene=gene, filename=filename, bytes_written=0, status=f"error:{last_error}")

    try:
        validate_gene_export(gene, data, destination)
    except DataValidationError as exc:
        print(f"{gene}: {exc}; keeping the previous file", file=sys.stderr)
        return DownloadResult(gene=gene, filename=filename, bytes_written=0, status=f"error:validation: {exc}")

    checksum = sha256_bytes(data)
    changed = write_bytes_if_changed(destination, gzip_bytes(data))
    keep_date = (
        not changed
        and previous is not None
        and previous.get("sha256") == checksum
        and previous.get("snapshotDate")
    )
    return DownloadResult(
        gene=gene,
        filename=filename,
        bytes_written=destination.stat().st_size,
        status=STATUS_OK,
        sha256=checksum,
        snapshot_date=previous["snapshotDate"] if keep_date and previous else snapshot_date,
        changed=changed,
    )


def validate_gene_export(gene: str, data: bytes, previous_path: Path) -> None:
    """Sanity gate: expected columns, and no sharp drop in rows versus the previous file for this gene."""
    rows = csv_reader(data)
    header = next(rows, [])
    check_required_columns(header, REQUIRED_COLUMNS, f"ClinMAVE {gene}")
    row_count = sum(1 for row in rows if row)
    check_row_count(row_count, count_csv_rows(previous_path), f"ClinMAVE {gene}")


def _result_from_existing(
    gene: str, destination: Path, previous: dict[str, str] | None, snapshot_date: str
) -> DownloadResult:
    checksum = sha256_bytes(gzip.decompress(destination.read_bytes()))
    same = previous is not None and previous.get("sha256") == checksum
    return DownloadResult(
        gene=gene,
        filename=destination.name,
        bytes_written=destination.stat().st_size,
        status=STATUS_OK,
        sha256=checksum,
        snapshot_date=(previous or {}).get("snapshotDate", "") if same else snapshot_date,
    )


def write_manifest(path: Path, results: list[DownloadResult]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=MANIFEST_FIELDS, lineterminator="\n")
        writer.writeheader()
        for result in sorted(results, key=lambda item: item.gene):
            writer.writerow(
                {
                    "gene": result.gene,
                    "filename": result.filename,
                    "bytes": result.bytes_written,
                    "sha256": result.sha256,
                    "snapshotDate": result.snapshot_date,
                    "status": result.status,
                }
            )


def collect_publications(output_dir: Path, results: list[DownloadResult]) -> list[str]:
    """Distinct PubMed IDs in the downloaded exports, so SOURCE.md records the set.

    A refresh that adds a publication shows up as a diff here, which is the cue to
    judge the new study and add rows to ``data/clinmave_assay_scope.csv``.
    """
    pmids: set[str] = set()
    for result in results:
        if result.status != STATUS_OK:
            continue
        file_path = output_dir / result.filename
        if not file_path.exists():
            continue
        try:
            with gzip.open(file_path, "rt", encoding="utf-8-sig", newline="") as handle:
                for row in csv.DictReader(handle):
                    pmid = (row.get("Publication") or "").strip()
                    if pmid:
                        pmids.add(pmid)
        except (OSError, csv.Error):
            continue
    return sorted(pmids)


def write_source_file(
    path: Path,
    results: list[DownloadResult],
    oncokb_path: Path,
    publications: list[str] | None = None,
) -> None:
    ok = [result for result in results if result.status == STATUS_OK]
    dates = sorted({result.snapshot_date for result in ok if result.snapshot_date})
    oncokb_manifest = read_manifest(manifest_path_for(oncokb_path)) or {}
    oncokb_version = oncokb_manifest.get("sourceVersion", "unknown")
    oncokb_date = oncokb_manifest.get("snapshotDate", "unknown")
    date_text = dates[0] if len(dates) == 1 else (f"{dates[0]} to {dates[-1]}" if dates else "unknown")
    lines = [
        "# ClinMAVE data (functional evidence)",
        "",
        "Generated by `python -m app.services.utilities.clinmave_downloader`. Do not edit by hand.",
        "",
        f"- Source: ClinMAVE ({CLINMAVE_BASE_URL}), per-gene variant exports",
        "- Panel rule: every ClinMAVE gene with an OncoKB Cancer Gene List role "
        "(ONCOGENE, TSG, or ONCOGENE_AND_TSG); see docs/v2-design.md section 5.2",
        f"- OncoKB Cancer Gene List used: {oncokb_path.name}, data version {oncokb_version}, "
        f"downloaded {oncokb_date}",
        f"- Genes: {len(ok)}",
        f"- Snapshot date(s): {date_text} (per gene in `{MANIFEST_FILENAME}`)",
        "- Files: `variants.<GENE>.csv.gz`, the ClinMAVE CSV export, gzip-compressed without other changes",
        f"- `{MANIFEST_FILENAME}`: compressed size, SHA-256 of the uncompressed CSV, snapshot date, status",
        "- ClinMAVE publishes no version numbers or release schedule; snapshot dates are the version record.",
    ]
    if publications is not None:
        lines += [
            "",
            "## Publications in this snapshot",
            "",
            "**On every refresh, diff this list.** Each study needs a judgement about what its "
            "Gain-of-function, Loss-of-function and Functionally normal calls may be used for, "
            "recorded as rows in `data/clinmave_assay_scope.csv`. A publication with no row there "
            "falls through to today's behaviour, which scores every result at full strength in "
            "both directions — see `functional-data-design.md` section 6.1.",
            "",
            f"- Count: {len(publications)}",
            "- PubMed IDs: " + ", ".join(publications),
        ]
    lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")


def main(argv: Iterable[str] | None = None) -> int:
    args = parse_args(argv)
    output_dir = args.out_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = output_dir / MANIFEST_FILENAME
    previous_rows = read_manifest_rows(manifest_path)
    snapshot_date = today_iso()

    client = ClinMaveClient(timeout_seconds=args.timeout_seconds)
    clinmave_genes = client.fetch_clinmave_genes()

    explicit = requested_genes(args)
    full_panel = not explicit
    genes = panel_genes(clinmave_genes, args.oncokb_file) if full_panel else explicit
    if full_panel:
        # Checked before downloading or removing anything, so a broken gene list cannot empty the panel.
        try:
            check_row_count(len(genes), len(previous_rows) or None, "ClinMAVE panel genes")
        except DataValidationError as exc:
            print(f"{exc}; nothing changed", file=sys.stderr)
            return 1

    results: list[DownloadResult] = []
    for gene in genes:
        if gene not in clinmave_genes:
            result = DownloadResult(gene=gene, filename=gene_filename(gene), bytes_written=0, status=STATUS_NOT_IN_CLINMAVE)
        else:
            result = download_gene_with_retries(
                client=client,
                gene=gene,
                output_dir=output_dir,
                skip_existing=args.skip_existing,
                retries=args.retries,
                previous=previous_rows.get(gene),
                snapshot_date=snapshot_date,
            )
        results.append(result)
        print(f"{result.gene}: {result.status} ({result.bytes_written} bytes{', changed' if result.changed else ''})")

    if full_panel:
        panel = set(genes)
        for stale in sorted(output_dir.glob("variants.*.csv*")):
            gene = stale.name.split(".")[1]
            if gene not in panel or not stale.name.endswith(".csv.gz"):
                stale.unlink()
                print(f"removed {stale.name} (not in panel)")
        manifest_results = results
    else:
        # Partial run: keep manifest rows for genes not requested this time.
        requested = {result.gene for result in results}
        kept = [
            DownloadResult(
                gene=row["gene"],
                filename=row["filename"],
                bytes_written=int(row.get("bytes") or 0),
                status=row.get("status", ""),
                sha256=row.get("sha256", ""),
                snapshot_date=row.get("snapshotDate", ""),
            )
            for gene, row in previous_rows.items()
            if gene not in requested
        ]
        manifest_results = kept + [result for result in results if result.status != STATUS_NOT_IN_CLINMAVE]

    write_manifest(manifest_path, manifest_results)
    if full_panel:
        write_source_file(
            output_dir / SOURCE_FILENAME,
            manifest_results,
            args.oncokb_file,
            publications=collect_publications(output_dir, manifest_results),
        )

    missing = [result.gene for result in results if result.status == STATUS_NOT_IN_CLINMAVE]
    if missing:
        print(f"not in ClinMAVE (skipped): {', '.join(missing)}", file=sys.stderr)
    error_count = sum(1 for result in results if result.status.startswith("error"))
    if error_count:
        print(f"completed with {error_count} gene download errors", file=sys.stderr)
        return 1
    print(f"completed: {sum(1 for result in results if result.status == STATUS_OK)} gene files")
    return 0


if __name__ == "__main__":  # pragma: no cover - CLI entrypoint
    raise SystemExit(main())
