"""Build the ClinMAVE supplement cache from curated per-study CSVs.

The supplement holds functional data for genes ClinMAVE does not yet cover, sent
to us directly by the ClinMAVE team. It lives in ``data/clinmave_supplement/``
rather than ``data/clinmave/`` because the downloader owns that directory and
deletes any file whose gene is not in the ClinMAVE panel; a supplement gene is
by definition not in the panel, so it would be removed on the next refresh.

Inputs are the source CSVs in ``data/clinmave_supplement/source/``. They use the
submitting study's own column names, which differ from the ClinMAVE per-gene
export. This module rewrites them into the export schema so the functional lane
can read both caches with one code path, and records every transformation in
``SOURCE.md``.

Functional classification mapping
---------------------------------
The Kircher 2019 TERT promoter MPRA reports promoter-activity labels rather than
ClinMAVE's three functional classifications. They map by direction of effect,
which keeps the supplement scoring the same way the main cache does for a gene
of the same role:

- ``Increased promoter activity``    -> ``Gain-of-function``
- ``Decreased promoter activity``    -> ``Loss-of-function``
- ``No significant effect detected`` -> ``Functionally normal``
- ``Not classified (<10 tags)``      -> dropped (the study drew no conclusion)

``Functionally normal`` passes through unchanged.

Usage:

    python -m app.services.utilities.clinmave_supplement_builder
"""

from __future__ import annotations

import argparse
import csv
import io
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable

from app.services.utilities.data_manifest import (
    gzip_bytes,
    sha256_bytes,
    today_iso,
    write_bytes_if_changed,
)


REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUTPUT_DIR = REPO_ROOT / "data" / "clinmave_supplement"
SOURCE_SUBDIR = "source"
SOURCE_FILENAME = "SOURCE.md"
MANIFEST_FILENAME = "build-manifest.csv"
MANIFEST_FIELDS = ["gene", "filename", "bytes", "sha256", "rowsIn", "rowsOut", "rowsDropped", "sourceFile"]

# The ClinMAVE per-gene export schema, which the functional lane reads.
EXPORT_COLUMNS = [
    "Identifier",
    "Chrom",
    "Position",
    "Ref/Alt",
    "Gene name",
    "Score",
    "Dataset ID",
    "Molecular consequence",
    "Functional description",
    "Phenotype",
    "Functional classification",
    "Publication",
]

CLASSIFICATION_MAP = {
    "functionally normal": "Functionally normal",
    "gain-of-function": "Gain-of-function",
    "loss-of-function": "Loss-of-function",
    "increased promoter activity": "Gain-of-function",
    "decreased promoter activity": "Loss-of-function",
    "no significant effect detected": "Functionally normal",
}
# Labels that carry no conclusion; their rows are dropped rather than guessed at.
CLASSIFICATION_DROP = {"not classified (<10 tags)"}

# The source files cite studies by DOI. The functional lane's assay-scope table
# (``data/clinmave_assay_scope.csv``) keys on PubMed ID, as the ClinMAVE export
# does, so the ``Publication`` column is written as a PMID and the DOI is kept in
# ``SOURCE.md``. An unmapped DOI is written through unchanged, which leaves the
# scope table silent on it and so scores it at full strength in both directions:
# add the PMID here whenever a new source file arrives.
PUBMED_ID_FOR_DOI = {
    "10.1038/s41467-019-11526-w": "31395865",  # Kircher et al., Nat Commun 2019 (TERT)
    "10.1016/j.cell.2021.01.012": "33606977",  # Hanna et al., Cell 2021 (IDH1)
}


@dataclass(slots=True)
class GeneBuild:
    gene: str
    rows: list[dict[str, str]] = field(default_factory=list)
    rows_in: int = 0
    dropped: Counter[str] = field(default_factory=Counter)
    source_file: str = ""


def _dataset_id(doi: str, model: str) -> str:
    """Stable per-study, per-model identifier, standing in for ClinMAVE's dataset IDs."""
    return f"supp:{doi}|{model}" if doi or model else "supp:unknown"


def convert_row(row: dict[str, str], source_file: str) -> tuple[str, dict[str, str]] | tuple[str, None]:
    """Return (gene, export row), or (gene, None) when the row carries no usable classification."""
    gene = (row.get("Gene symbol") or row.get("Gene name") or "").strip().upper()
    raw_classification = (row.get("functional classification") or row.get("Functional classification") or "").strip()
    key = raw_classification.lower()
    if key in CLASSIFICATION_DROP or key not in CLASSIFICATION_MAP:
        return gene, None

    ref = (row.get("Ref") or "").strip()
    alt = (row.get("Alt") or "").strip()
    model = (row.get("experimental model") or "").strip()
    phenotype = (row.get("phenotype") or "").strip()
    doi = (row.get("study DOI") or "").strip()
    chrom = (row.get("Chrom") or "").strip()

    return gene, {
        "Identifier": (row.get("Identifier") or "").strip(),
        "Chrom": f"chr{chrom}" if chrom and not chrom.startswith("chr") else chrom,
        "Position": (row.get("position") or row.get("Position") or "").strip(),
        "Ref/Alt": f"{ref}/{alt}" if ref or alt else "",
        "Gene name": gene,
        "Score": (row.get("score") or "").strip(),
        "Dataset ID": _dataset_id(doi, model),
        "Molecular consequence": "",
        "Functional description": f"{raw_classification} for {phenotype} in {model}".strip(),
        "Phenotype": phenotype,
        "Functional classification": CLASSIFICATION_MAP[key],
        "Publication": PUBMED_ID_FOR_DOI.get(doi, doi),
    }


def build_from_source(path: Path) -> dict[str, GeneBuild]:
    builds: dict[str, GeneBuild] = {}
    with path.open(newline="", encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle):
            gene, converted = convert_row(row, path.name)
            if not gene:
                continue
            build = builds.setdefault(gene, GeneBuild(gene=gene, source_file=path.name))
            build.rows_in += 1
            if converted is None:
                label = (row.get("functional classification") or "").strip() or "(blank)"
                build.dropped[label] += 1
                continue
            build.rows.append(converted)
    return builds


def write_gene_file(output_dir: Path, build: GeneBuild) -> tuple[str, int, str]:
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=EXPORT_COLUMNS, lineterminator="\n")
    writer.writeheader()
    writer.writerows(build.rows)
    data = buffer.getvalue().encode("utf-8")
    filename = f"variants.{build.gene}.csv.gz"
    destination = output_dir / filename
    write_bytes_if_changed(destination, gzip_bytes(data))
    return filename, destination.stat().st_size, sha256_bytes(data)


def write_manifest(path: Path, rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=MANIFEST_FIELDS, lineterminator="\n")
        writer.writeheader()
        for row in sorted(rows, key=lambda item: str(item["gene"])):
            writer.writerow(row)


def write_source_file(path: Path, builds: list[GeneBuild], source_files: Iterable[Path]) -> None:
    lines = [
        "# ClinMAVE supplement (functional evidence)",
        "",
        "Generated by `python -m app.services.utilities.clinmave_supplement_builder`. Do not edit by hand.",
        "",
        "Functional data for genes the public ClinMAVE release does not yet cover, provided by the",
        "ClinMAVE team (Chenyu Ma, Peking Union Medical College Hospital) on 2026-12-26 in response to",
        "a request for the Horak 2022 Table 1 genes. ClinMAVE's initial release covered coding variants",
        "only, with a floor of 100 variants per dataset, which excluded these studies.",
        "",
        "Of the five genes requested (EZH2, FLT3, IDH1, RB1, TERT), functional data was available for two.",
        "",
        "- Source files: `source/` (as received, unmodified)",
        "- Files: `variants.<GENE>.csv.gz`, rewritten into the ClinMAVE per-gene export schema",
        f"- `{MANIFEST_FILENAME}`: per gene, compressed size, SHA-256 of the uncompressed CSV, row counts",
        f"- Build date: {today_iso()}",
        "",
        "## Studies",
        "",
        "- IDH1: Hanna et al., Cell 2021 (doi:10.1016/j.cell.2021.01.012)",
        "- TERT: Kircher et al., Nature Communications 2019 (doi:10.1038/s41467-019-11526-w)",
        "",
        "## Transformations applied",
        "",
        "Column names are rewritten from the submitting study's schema into the ClinMAVE export schema.",
        "`Dataset ID` is synthesised as `supp:<study DOI>|<experimental model>`, since these rows carry no",
        "ClinMAVE dataset ID. `Molecular consequence` is left blank; the source file does not supply it.",
        "`Publication` is written as the study's PubMed ID rather than its DOI, so that the assay-scope",
        "table in `data/clinmave_assay_scope.csv` resolves these rows the same way it resolves the main",
        "cache: Kircher 2019 is PMID 31395865, Hanna 2021 is PMID 33606977.",
        "",
        "Promoter-activity labels from the TERT MPRA are mapped onto ClinMAVE's three classifications by",
        "direction of effect, so the supplement scores the same way the main cache does for a gene of the",
        "same role:",
        "",
        "| Source label | Mapped to |",
        "| --- | --- |",
        "| `Increased promoter activity` | Gain-of-function |",
        "| `Decreased promoter activity` | Loss-of-function |",
        "| `No significant effect detected` | Functionally normal |",
        "| `Not classified (<10 tags)` | dropped, the study drew no conclusion |",
        "| `Functionally normal` | unchanged |",
        "",
        "## Caveat from the submitters",
        "",
        "> Please note that these functional data are specific to the phenotypes assessed in each study",
        "> and should be interpreted with caution when used for oncogenicity prediction.",
        "",
        "The IDH1 rows read out cellular fitness and drug sensitivity in HT29 and MELJUSO, not IDH1",
        "neomorphic activity, and label R132C and R132H `Functionally normal`. Horak 2022 Table 1 scores",
        "both as Oncogenic with OS2. The scope table in `data/clinmave_assay_scope.csv` therefore admits",
        "nothing from them, and the IDH1 rows also cite non-MANE transcripts, so IDH1 changes no score.",
        "",
        "The TERT rows do. c.-124C>T and c.-146C>T go from VUS 5 to Likely Oncogenic 9, matching Horak,",
        "and c.-245T>C stays Benign because the scope table excludes all four of its no-effect rows, which",
        "is also how Horak read it. Reaching them needed a GRCh38 coordinate match key: a promoter variant",
        "resolves to no gene symbol and no MANE coding HGVS, so the transcript key alone never found these",
        "rows. See `evaluation/output/v3.1/evaluation-review-v3.1.md`.",
        "",
        "## Row counts",
        "",
        "| Gene | Rows in | Rows kept | Rows dropped |",
        "| --- | --- | --- | --- |",
    ]
    for build in sorted(builds, key=lambda item: item.gene):
        lines.append(f"| {build.gene} | {build.rows_in} | {len(build.rows)} | {sum(build.dropped.values())} |")
    lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")


def main(argv: Iterable[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build the ClinMAVE supplement cache from source CSVs.")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    args = parser.parse_args(list(argv) if argv is not None else None)

    output_dir = args.out_dir.resolve()
    source_dir = output_dir / SOURCE_SUBDIR
    if not source_dir.is_dir():
        print(f"no source directory at {source_dir}")
        return 1

    source_files = sorted(source_dir.glob("*.csv"))
    if not source_files:
        print(f"no source CSVs in {source_dir}")
        return 1

    all_builds: dict[str, GeneBuild] = {}
    for source_file in source_files:
        for gene, build in build_from_source(source_file).items():
            if gene in all_builds:
                all_builds[gene].rows.extend(build.rows)
                all_builds[gene].rows_in += build.rows_in
                all_builds[gene].dropped.update(build.dropped)
            else:
                all_builds[gene] = build

    manifest_rows: list[dict[str, object]] = []
    for build in sorted(all_builds.values(), key=lambda item: item.gene):
        filename, size, checksum = write_gene_file(output_dir, build)
        manifest_rows.append(
            {
                "gene": build.gene,
                "filename": filename,
                "bytes": size,
                "sha256": checksum,
                "rowsIn": build.rows_in,
                "rowsOut": len(build.rows),
                "rowsDropped": sum(build.dropped.values()),
                "sourceFile": build.source_file,
            }
        )
        dropped = ", ".join(f"{label}: {count}" for label, count in build.dropped.most_common()) or "none"
        print(f"{build.gene}: {len(build.rows)} rows kept of {build.rows_in} (dropped - {dropped})")

    write_manifest(output_dir / MANIFEST_FILENAME, manifest_rows)
    write_source_file(output_dir / SOURCE_FILENAME, list(all_builds.values()), source_files)
    print(f"completed: {len(manifest_rows)} gene files in {output_dir}")
    return 0


if __name__ == "__main__":  # pragma: no cover - CLI entrypoint
    raise SystemExit(main())
