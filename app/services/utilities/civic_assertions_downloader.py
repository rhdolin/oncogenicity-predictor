"""Snapshot CIViC oncogenicity assertions (docs/v2-design.md section 5.8).

In v2, a CIViC oncogenicity assertion (status Accepted or Submitted,
significance Oncogenic or Likely Oncogenic) establishes a variant as oncogenic
for OS1/OM4, alongside ClinVar. The predictive lane reads a local snapshot; it
never calls CIViC at prediction time.

CIViC's nightly TSV contains only Accepted assertions and has no status column,
so this script queries CIViC's public GraphQL API (no key needed) for every
oncogenicity-type assertion and keeps those with status Accepted or Submitted.

Output: ``data/civic/oncogenicity_assertions.tsv``, one row per assertion and
variant of its molecular profile, sorted by assertion ID. All significances
are kept (including benign and VUS) so the snapshot is a complete record; the
predictive lane decides what to index. Columns:

- assertionId, status, significance, direction, disease
- molecularProfile: the CIViC molecular profile name (e.g. ``IDH1 R132H``)
- variantCount: number of variants in the molecular profile
- variantType: CIViC variant type (``GeneVariant``, ``FusionVariant``, ...)
- gene, variant: gene symbol and CIViC variant name (e.g. ``R132H``)
- caid: ClinGen Allele Registry ID, when CIViC has one

Provenance: ``data/civic/oncogenicity_assertions.tsv.manifest.json``. CIViC data
is CC0. The table and manifest are only rewritten when the content changes.

Usage:

    python -m app.services.utilities.civic_assertions_downloader
"""

from __future__ import annotations

import argparse
import collections
import csv
import io
import json
import ssl
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any, Callable, Iterable

from app.services.utilities.data_manifest import (
    check_row_count,
    count_csv_rows,
    manifest_path_for,
    sha256_bytes,
    today_iso,
    write_bytes_if_changed,
    write_manifest,
)


CIVIC_GRAPHQL_URL = "https://civicdb.org/api/graphql"
KEPT_STATUSES = ("ACCEPTED", "SUBMITTED")
PAGE_SIZE = 50
DEFAULT_TIMEOUT_SECONDS = 60
MAX_ATTEMPTS = 4

REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUTPUT_PATH = REPO_ROOT / "data" / "civic" / "oncogenicity_assertions.tsv"
OUTPUT_FIELDS = [
    "assertionId",
    "status",
    "significance",
    "direction",
    "disease",
    "molecularProfile",
    "variantCount",
    "variantType",
    "gene",
    "variant",
    "caid",
]

ASSERTIONS_QUERY = """
query OncogenicAssertions($first: Int!, $after: String) {
  assertions(first: $first, after: $after, assertionType: ONCOGENIC, status: ALL) {
    pageInfo { hasNextPage endCursor }
    nodes {
      id
      status
      significance
      assertionDirection
      disease { name }
      molecularProfile {
        name
        variants {
          __typename
          name
          ... on GeneVariant { alleleRegistryId feature { name } }
          ... on FactorVariant { feature { name } }
          ... on FusionVariant { feature { name } }
        }
      }
    }
  }
}
"""

PostFn = Callable[[dict[str, Any]], dict[str, Any]]


def post_graphql(payload: dict[str, Any], timeout_seconds: int = DEFAULT_TIMEOUT_SECONDS) -> dict[str, Any]:
    request = urllib.request.Request(
        CIVIC_GRAPHQL_URL,
        data=json.dumps(payload).encode("utf-8"),
        headers={
            "Content-Type": "application/json",
            "Accept": "application/json",
            "User-Agent": "oncogenicity-predictor-data-refresh",
        },
    )
    for attempt in range(1, MAX_ATTEMPTS + 1):
        try:
            with urllib.request.urlopen(
                request, timeout=timeout_seconds, context=ssl.create_default_context()
            ) as response:
                body = json.load(response)
            if body.get("errors"):
                raise ValueError(f"CIViC GraphQL errors: {body['errors']}")
            return body
        except (urllib.error.URLError, TimeoutError) as exc:  # pragma: no cover - network variability
            if attempt == MAX_ATTEMPTS:
                raise
            delay = 5 * 2 ** (attempt - 1)
            print(f"CIViC request failed ({exc}); retrying in {delay}s", file=sys.stderr)
            time.sleep(delay)
    raise RuntimeError("unreachable")


def fetch_assertions(post: PostFn) -> list[dict[str, Any]]:
    nodes: list[dict[str, Any]] = []
    after: str | None = None
    while True:
        body = post({"query": ASSERTIONS_QUERY, "variables": {"first": PAGE_SIZE, "after": after}})
        page = body["data"]["assertions"]
        nodes.extend(page["nodes"])
        if not page["pageInfo"]["hasNextPage"]:
            return nodes
        after = page["pageInfo"]["endCursor"]


def assertions_to_rows(nodes: list[dict[str, Any]]) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for node in sorted(nodes, key=lambda item: int(item["id"])):
        if node.get("status") not in KEPT_STATUSES:
            continue
        profile = node.get("molecularProfile") or {}
        variants = profile.get("variants") or []
        for variant in variants:
            rows.append(
                {
                    "assertionId": f"AID{node['id']}",
                    "status": node.get("status") or "",
                    "significance": node.get("significance") or "",
                    "direction": node.get("assertionDirection") or "",
                    "disease": ((node.get("disease") or {}).get("name") or ""),
                    "molecularProfile": profile.get("name") or "",
                    "variantCount": str(len(variants)),
                    "variantType": variant.get("__typename") or "",
                    "gene": ((variant.get("feature") or {}).get("name") or ""),
                    "variant": variant.get("name") or "",
                    "caid": variant.get("alleleRegistryId") or "",
                }
            )
            rows[-1] = {key: " ".join(value.split()) for key, value in rows[-1].items()}
    return rows


def render_tsv(rows: list[dict[str, str]]) -> bytes:
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=OUTPUT_FIELDS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue().encode("utf-8")


def parse_args(argv: Iterable[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Snapshot CIViC oncogenicity assertions (Accepted + Submitted).")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUTPUT_PATH)
    parser.add_argument("--timeout-seconds", type=int, default=DEFAULT_TIMEOUT_SECONDS)
    return parser.parse_args(list(argv) if argv is not None else None)


def main(argv: Iterable[str] | None = None) -> int:
    args = parse_args(argv)
    nodes = fetch_assertions(lambda payload: post_graphql(payload, args.timeout_seconds))
    rows = assertions_to_rows(nodes)
    check_row_count(len(rows), count_csv_rows(args.out, delimiter="\t"), "CIViC oncogenicity assertions")
    data = render_tsv(rows)
    changed = write_bytes_if_changed(args.out, data)
    if changed:
        assertion_ids = {row["assertionId"] for row in rows}
        by_status_significance = collections.Counter(
            f"{row['status']}/{row['significance']}" for row in {row["assertionId"]: row for row in rows}.values()
        )
        write_manifest(
            manifest_path_for(args.out),
            {
                "source": "CIViC oncogenicity assertions (GraphQL API)",
                "sourceUrl": CIVIC_GRAPHQL_URL,
                "snapshotDate": today_iso(),
                "license": "CC0",
                "statuses": list(KEPT_STATUSES),
                "assertions": len(assertion_ids),
                "rows": len(rows),
                "assertionsByStatusAndSignificance": dict(sorted(by_status_significance.items())),
                "sha256": sha256_bytes(data),
                "notes": "All Accepted and Submitted oncogenicity-type assertions. The predictive lane indexes only "
                "Oncogenic / Likely Oncogenic single-variant GeneVariant assertions for OS1/OM4. "
                "Design: docs/v2-design.md section 5.8.",
            },
        )
    print(f"CIViC assertions: {'updated' if changed else 'unchanged'}, {len(rows)} rows ({args.out})")
    return 0


if __name__ == "__main__":  # pragma: no cover - CLI entrypoint
    raise SystemExit(main())
