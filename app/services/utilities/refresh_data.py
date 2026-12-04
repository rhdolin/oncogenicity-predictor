"""Refresh every automatically downloadable curated data source (docs/v2-design.md section 4).

Runs, in order:

1. OncoKB Cancer Gene List (the others use its gene roles)
2. ClinMAVE panel
3. CIViC oncogenicity assertions
4. cBioPortal hotspot supplement

Only plain downloads are included, so the refresh can run unattended. Sources
that need review or are static are not refreshed here and are listed in the
summary as reminders: the ClinGen OM1 domain builder (run on demand; its
output is reviewed), the Cancer Hotspots workbook and the TERT non-coding table
(static), and the OP2 rules (curated in this repository).

Every downloader only rewrites data whose content changed, so a run with no new
upstream data leaves the repository unchanged. A source that fails does not stop
the others; the command exits with status 1 if any source failed.

The monthly GitHub Actions workflow (``.github/workflows/data-refresh.yml``)
runs this command and opens a pull request when data changed, using the
``--summary-file`` output as the pull request description.

Usage:

    python -m app.services.utilities.refresh_data
    python -m app.services.utilities.refresh_data --summary-file refresh-summary.md
"""

from __future__ import annotations

import argparse
import hashlib
import traceback
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Iterable

from app.services.utilities import (
    civic_assertions_downloader,
    clinmave_downloader,
    hotspot_supplement_builder,
    oncokb_gene_list,
)
from app.services.utilities.data_manifest import count_csv_rows, read_manifest, today_iso


REPO_ROOT = Path(__file__).resolve().parents[3]
DATA_DIR = REPO_ROOT / "data"


@dataclass
class Source:
    key: str
    label: str
    run: Callable[[list[str]], int]
    paths: list[Path]
    manifest: Path | None = None
    count: Callable[[], int | None] | None = None
    unit: str = "rows"


@dataclass
class SourceResult:
    source: Source
    changed: bool = False
    failed: bool = False
    error: str = ""
    snapshot_date: str = ""
    changed_files: list[str] = field(default_factory=list)
    count_before: int | None = None
    count_after: int | None = None


SOURCES: list[Source] = [
    Source(
        key="oncokb",
        label="OncoKB Cancer Gene List",
        run=oncokb_gene_list.main,
        paths=[DATA_DIR / "OncoKB_CancerGeneList.tsv", DATA_DIR / "OncoKB_CancerGeneList.tsv.manifest.json"],
        manifest=DATA_DIR / "OncoKB_CancerGeneList.tsv.manifest.json",
        count=lambda: count_csv_rows(DATA_DIR / "OncoKB_CancerGeneList.tsv", delimiter="\t"),
        unit="genes",
    ),
    Source(
        key="clinmave",
        label="ClinMAVE panel",
        run=clinmave_downloader.main,
        paths=[DATA_DIR / "clinmave"],
        count=lambda: len(list((DATA_DIR / "clinmave").glob("variants.*.csv.gz"))),
        unit="genes",
    ),
    Source(
        key="civic",
        label="CIViC oncogenicity assertions",
        run=civic_assertions_downloader.main,
        paths=[DATA_DIR / "civic"],
        manifest=DATA_DIR / "civic" / "oncogenicity_assertions.tsv.manifest.json",
        count=lambda: count_csv_rows(DATA_DIR / "civic" / "oncogenicity_assertions.tsv", delimiter="\t"),
    ),
    Source(
        key="hotspotSupplement",
        label="cBioPortal hotspot supplement",
        run=hotspot_supplement_builder.main,
        paths=[DATA_DIR / "hotspots_supplement.csv", DATA_DIR / "hotspots_supplement.csv.manifest.json"],
        manifest=DATA_DIR / "hotspots_supplement.csv.manifest.json",
        count=lambda: count_csv_rows(DATA_DIR / "hotspots_supplement.csv"),
    ),
]

NOT_REFRESHED = [
    "ClinGen OM1 domain table: run `python -m app.services.utilities.clingen_om1_seed_builder` on demand and review "
    "its output and flags (not part of the unattended refresh).",
    "Cancer Hotspots workbook (`data/hotspots_v2.xlsx`): static; no upstream refresh.",
    "TERT non-coding hotspot table (`data/noncoding_hotspots.csv`): static snapshot.",
    "OP2 rules (`data/op2_rules.csv`): curated in this repository.",
]


def fingerprint(paths: Iterable[Path]) -> dict[str, str]:
    """SHA-256 of every file under the given paths, keyed by repo-relative path."""
    digests: dict[str, str] = {}
    for path in paths:
        files = sorted(p for p in path.rglob("*") if p.is_file()) if path.is_dir() else ([path] if path.exists() else [])
        for file in files:
            name = str(file.relative_to(REPO_ROOT)) if file.is_relative_to(REPO_ROOT) else str(file)
            digests[name] = hashlib.sha256(file.read_bytes()).hexdigest()
    return digests


def run_source(source: Source) -> SourceResult:
    result = SourceResult(source=source)
    before = fingerprint(source.paths)
    result.count_before = source.count() if source.count else None
    try:
        exit_code = source.run([])
        if exit_code:
            result.failed = True
            result.error = f"exited with status {exit_code}"
    except Exception as exc:  # noqa: BLE001 - one failing source must not stop the others
        result.failed = True
        result.error = f"{type(exc).__name__}: {exc}"
        traceback.print_exc()
    after = fingerprint(source.paths)
    result.changed_files = sorted(name for name in set(before) | set(after) if before.get(name) != after.get(name))
    result.changed = bool(result.changed_files)
    result.count_after = source.count() if source.count else None
    if source.manifest is not None:
        result.snapshot_date = (read_manifest(source.manifest) or {}).get("snapshotDate", "")
    elif source.key == "clinmave":
        result.snapshot_date = today_iso() if result.changed else ""
    return result


def render_summary(results: list[SourceResult]) -> str:
    changed = [result for result in results if result.changed]
    failed = [result for result in results if result.failed]
    lines = [f"# Curated data refresh {today_iso()}", ""]
    if changed:
        lines += ["## Changed sources", ""]
        for result in changed:
            date = f", snapshot {result.snapshot_date}" if result.snapshot_date else ""
            lines.append(f"- **{result.source.label}**{date}: {len(result.changed_files)} file(s) changed")
        lines += [
            "",
            "## Draft changelog entry (minor version)",
            "",
            "```markdown",
            "### Data",
            *[
                f"- {result.source.label} refreshed"
                + (f" (snapshot {result.snapshot_date})." if result.snapshot_date else ".")
                for result in changed
            ],
            "```",
            "",
        ]
    else:
        lines += ["No data changed.", ""]
    if failed:
        lines += ["## Failed sources", ""]
        lines += [f"- **{result.source.label}**: {result.error}" for result in failed]
        lines.append("")
    counted = [result for result in results if result.count_before is not None or result.count_after is not None]
    if counted:
        lines += ["## Size before → after", ""]
        for result in counted:
            before = "none" if result.count_before is None else f"{result.count_before:,}"
            after = "none" if result.count_after is None else f"{result.count_after:,}"
            lines.append(f"- {result.source.label}: {before} → {after} {result.source.unit}")
        lines.append("")
    lines += ["## Not refreshed automatically (check by hand if needed)", ""]
    lines += [f"- {item}" for item in NOT_REFRESHED]
    lines += [
        "",
        "Review the data diffs, bump the minor version (`app/version.py`), add the changelog entry, then merge.",
        "",
    ]
    return "\n".join(lines)


def parse_args(argv: Iterable[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Refresh all automatically downloadable curated data sources.")
    parser.add_argument("--summary-file", type=Path, default=None, help="Write a markdown summary to this file.")
    parser.add_argument(
        "--only",
        action="append",
        choices=[source.key for source in SOURCES],
        default=[],
        help="Refresh only these sources (repeatable). Default: all.",
    )
    return parser.parse_args(list(argv) if argv is not None else None)


def main(argv: Iterable[str] | None = None) -> int:
    args = parse_args(argv)
    sources = [source for source in SOURCES if not args.only or source.key in args.only]
    results = []
    for source in sources:
        print(f"== {source.label}", flush=True)
        results.append(run_source(source))
    summary = render_summary(results)
    print(summary)
    if args.summary_file:
        args.summary_file.write_text(summary, encoding="utf-8")
    return 1 if any(result.failed for result in results) else 0


if __name__ == "__main__":  # pragma: no cover - CLI entrypoint
    raise SystemExit(main())
