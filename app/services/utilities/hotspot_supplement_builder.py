"""Build the cBioPortal hotspot supplement (docs/v2-design.md section 5.7).

The Cancer Hotspots workbook (``data/hotspots_v2.xlsx``) comes mainly from solid
tumors, so well-known hematologic hotspots (e.g. FLT3 D835, EZH2 Y646) fall
short of the OS3/OM3 thresholds. This builder counts patients per residue and
per protein change in a fixed set of public cBioPortal cohorts, and writes
``data/hotspots_supplement.csv``. The hotspot lane uses the higher of the two
sources' counts; the supplement only ever supplies OM3/OS3, never OP3.

Rules (fixed by design; changing them is a deliberate, changelogged decision):

- Cohorts: the largest public pan-cancer cohort plus the largest public cohort
  for each of AML, MDS, CLL, and DLBCL (``COHORTS``).
- Genes: OncoKB Cancer Gene List genes with an ONCOGENE, TSG, or
  ONCOGENE_AND_TSG role.
- Variants: single-residue protein changes (missense and nonsense) only.
- Patients are counted once per residue and per change across cohorts. MSK
  cohorts share patient IDs (``P-...``); other patients are keyed by study.
- Only changes seen in at least ``MIN_CHANGE_PATIENTS`` patients are kept, since
  only those can reach OM3/OS3.

Output columns: gene, residue, protein_change, residue_patients (unique
patients with any qualifying change at the residue), change_patients (unique
patients with this exact change). Provenance is in
``data/hotspots_supplement.csv.manifest.json``. The table and manifest are only
rewritten when the table content changes.

Usage:

    python -m app.services.utilities.hotspot_supplement_builder
"""

from __future__ import annotations

import argparse
import collections
import csv
import io
import json
import re
import ssl
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any, Callable, Iterable

from app.services.utilities.data_manifest import (
    DataValidationError,
    check_row_count,
    count_csv_rows,
    manifest_path_for,
    read_manifest,
    sha256_bytes,
    today_iso,
    write_bytes_if_changed,
    write_manifest,
)
from app.services.utilities.oncokb_gene_list import (
    DEFAULT_GENE_LIST_PATH as DEFAULT_ONCOKB_PATH,
    read_role_genes,
)


CBIOPORTAL_API_URL = "https://www.cbioportal.org/api"
COHORTS = (
    "msk_impact_50k_2026",  # pan-cancer
    "aml_target_gdc",  # AML
    "mds_mskcc_2020",  # MDS
    "cll_broad_2022",  # CLL
    "dlbcl_duke_2017",  # DLBCL
)
MIN_CHANGE_PATIENTS = 10
GENE_BATCH_SIZE = 200
DEFAULT_TIMEOUT_SECONDS = 600
MAX_ATTEMPTS = 4

REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUTPUT_PATH = REPO_ROOT / "data" / "hotspots_supplement.csv"
OUTPUT_FIELDS = ["gene", "residue", "protein_change", "residue_patients", "change_patients"]

SINGLE_RESIDUE_CHANGE = re.compile(r"^([A-Z])(\d+)([A-Z*])$")

PostFn = Callable[[str, dict[str, Any]], list[dict[str, Any]]]


def post_json(url: str, body: dict[str, Any], timeout_seconds: int = DEFAULT_TIMEOUT_SECONDS) -> Any:
    request = urllib.request.Request(
        url,
        data=json.dumps(body).encode("utf-8"),
        headers={"Content-Type": "application/json", "Accept": "application/json"},
    )
    for attempt in range(1, MAX_ATTEMPTS + 1):
        try:
            with urllib.request.urlopen(
                request, timeout=timeout_seconds, context=ssl.create_default_context()
            ) as response:
                return json.load(response)
        except (urllib.error.URLError, TimeoutError) as exc:  # pragma: no cover - network variability
            if attempt == MAX_ATTEMPTS:
                raise
            delay = 5 * 2 ** (attempt - 1)
            print(f"cBioPortal request failed ({exc}); retrying in {delay}s", file=sys.stderr)
            time.sleep(delay)
    raise RuntimeError("unreachable")


def patient_key(study: str, patient_id: str) -> str:
    return patient_id if patient_id.startswith("P-") else f"{study}:{patient_id}"


def count_patients(
    genes_by_entrez: dict[int, str],
    post: PostFn,
    cohorts: Iterable[str] = COHORTS,
) -> tuple[dict[tuple[str, str], set[str]], dict[tuple[str, str], set[str]], dict[str, int]]:
    """Return (patients per (gene, change), patients per (gene, residue), records per cohort)."""
    change_patients: dict[tuple[str, str], set[str]] = collections.defaultdict(set)
    residue_patients: dict[tuple[str, str], set[str]] = collections.defaultdict(set)
    records_per_cohort: dict[str, int] = collections.Counter()
    entrez_ids = sorted(genes_by_entrez)
    for study in cohorts:
        for start in range(0, len(entrez_ids), GENE_BATCH_SIZE):
            batch = entrez_ids[start : start + GENE_BATCH_SIZE]
            mutations = post(
                f"{CBIOPORTAL_API_URL}/molecular-profiles/{study}_mutations/mutations/fetch?projection=SUMMARY",
                {"entrezGeneIds": batch, "sampleListId": f"{study}_all"},
            )
            for mutation in mutations:
                change = (mutation.get("proteinChange") or "").removeprefix("p.")
                match = SINGLE_RESIDUE_CHANGE.match(change)
                gene = genes_by_entrez.get(mutation.get("entrezGeneId"))
                if not match or not gene:
                    continue
                key = patient_key(study, str(mutation.get("patientId") or ""))
                change_patients[(gene, change)].add(key)
                residue_patients[(gene, match.group(1) + match.group(2))].add(key)
                records_per_cohort[study] += 1
    return change_patients, residue_patients, dict(records_per_cohort)


def build_rows(
    change_patients: dict[tuple[str, str], set[str]],
    residue_patients: dict[tuple[str, str], set[str]],
    min_change_patients: int = MIN_CHANGE_PATIENTS,
) -> list[dict[str, str]]:
    rows = []
    for (gene, change), patients in sorted(change_patients.items()):
        if len(patients) < min_change_patients:
            continue
        match = SINGLE_RESIDUE_CHANGE.match(change)
        assert match is not None
        residue = match.group(1) + match.group(2)
        rows.append(
            {
                "gene": gene,
                "residue": residue,
                "protein_change": change,
                "residue_patients": str(len(residue_patients[(gene, residue)])),
                "change_patients": str(len(patients)),
            }
        )
    return rows


def render_csv(rows: list[dict[str, str]]) -> bytes:
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=OUTPUT_FIELDS, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue().encode("utf-8")


def parse_args(argv: Iterable[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build the cBioPortal hotspot supplement table.")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUTPUT_PATH)
    parser.add_argument("--oncokb-file", type=Path, default=DEFAULT_ONCOKB_PATH)
    parser.add_argument("--timeout-seconds", type=int, default=DEFAULT_TIMEOUT_SECONDS)
    return parser.parse_args(list(argv) if argv is not None else None)


def main(argv: Iterable[str] | None = None) -> int:
    args = parse_args(argv)
    genes_by_entrez = {
        gene.entrez_gene_id: gene.symbol
        for gene in read_role_genes(args.oncokb_file)
        if gene.entrez_gene_id is not None
    }

    def post(url: str, body: dict[str, Any]) -> list[dict[str, Any]]:
        return post_json(url, body, args.timeout_seconds)

    change_patients, residue_patients, records = count_patients(genes_by_entrez, post)
    for study in COHORTS:
        print(f"{study}: {records.get(study, 0)} qualifying mutation records")
    empty_cohorts = [study for study in COHORTS if not records.get(study)]
    if empty_cohorts:
        raise DataValidationError(
            f"hotspot supplement: no qualifying mutation records from {empty_cohorts}; "
            "the cohort or the cBioPortal mutation format may have changed"
        )

    rows = build_rows(change_patients, residue_patients)
    check_row_count(len(rows), count_csv_rows(args.out), "hotspot supplement")
    data = render_csv(rows)
    changed = write_bytes_if_changed(args.out, data)
    if changed:
        oncokb_manifest = read_manifest(manifest_path_for(args.oncokb_file)) or {}
        write_manifest(
            manifest_path_for(args.out),
            {
                "source": "cBioPortal public API (patients deduplicated across cohorts)",
                "sourceUrl": CBIOPORTAL_API_URL,
                "snapshotDate": today_iso(),
                "cohorts": list(COHORTS),
                "cohortRule": "largest public pan-cancer cohort + largest public cohort per AML, MDS, CLL, DLBCL",
                "genes": f"OncoKB Cancer Gene List ONCOGENE/TSG/ONCOGENE_AND_TSG ({len(genes_by_entrez)} genes, "
                f"OncoKB data version {oncokb_manifest.get('sourceVersion', 'unknown')})",
                "variants": "single-residue protein changes (missense, nonsense)",
                "minChangePatients": MIN_CHANGE_PATIENTS,
                "columns": {
                    "residue_patients": "unique patients with any qualifying change at the residue",
                    "change_patients": "unique patients with this exact change",
                },
                "rows": len(rows),
                "sha256": sha256_bytes(data),
                "notes": "Supplies OM3/OS3 only, never OP3 (OP3 comes from Cancer Hotspots). "
                "Design: docs/v2-design.md section 5.7.",
            },
        )
    print(f"hotspot supplement: {'updated' if changed else 'unchanged'}, {len(rows)} rows ({args.out})")
    return 0


if __name__ == "__main__":  # pragma: no cover - CLI entrypoint
    raise SystemExit(main())
