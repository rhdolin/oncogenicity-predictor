"""CIViC oncogenicity assertions as a second OS1/OM4 source (docs/v2-design.md section 5.8).

A CIViC oncogenicity assertion is a complete Horak-SOP classification of one
variant by CIViC curators. Assertions with significance Oncogenic or Likely
Oncogenic (status Accepted or Submitted) establish a variant as oncogenic,
alongside ClinVar. Disease does not matter for OS1/OM4; it is recorded.

The snapshot ``data/civic/oncogenicity_assertions.tsv`` (written by
``app/services/utilities/civic_assertions_downloader.py``) is loaded once into
in-memory lookups. Only single-variant ``GeneVariant`` assertions are indexed;
fusions and multi-variant molecular profiles are skipped. No network calls are
made at prediction time.
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path


CIVIC_ASSERTIONS_PATH = Path(__file__).resolve().parents[3] / "data" / "civic" / "oncogenicity_assertions.tsv"
ESTABLISHING_SIGNIFICANCES = {"ONCOGENIC", "LIKELY_ONCOGENIC"}
SINGLE_RESIDUE_SUBSTITUTION = re.compile(r"^([A-Z])(\d+)([A-Z])$")


@dataclass(frozen=True)
class CivicAssertion:
    assertion_id: str
    status: str
    significance: str
    disease: str
    gene: str
    variant: str
    caid: str

    def to_matched_data(self, matched_by: str) -> dict[str, str]:
        return {
            "assertionId": self.assertion_id,
            "status": self.status.title(),
            "significance": self.significance.replace("_", " ").title(),
            "disease": self.disease,
            "gene": self.gene,
            "variant": self.variant,
            "caid": self.caid,
            "matchedBy": matched_by,
        }


@dataclass(frozen=True)
class CivicIndex:
    by_caid: dict[str, tuple[CivicAssertion, ...]]
    by_change: dict[tuple[str, str], tuple[CivicAssertion, ...]]
    by_residue: dict[tuple[str, str], tuple[CivicAssertion, ...]]


EMPTY_CIVIC_INDEX = CivicIndex(by_caid={}, by_change={}, by_residue={})


@lru_cache(maxsize=1)
def load_civic_index() -> CivicIndex:
    if not CIVIC_ASSERTIONS_PATH.exists():
        return EMPTY_CIVIC_INDEX
    by_caid: dict[str, list[CivicAssertion]] = {}
    by_change: dict[tuple[str, str], list[CivicAssertion]] = {}
    by_residue: dict[tuple[str, str], list[CivicAssertion]] = {}
    with CIVIC_ASSERTIONS_PATH.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if (row.get("significance") or "") not in ESTABLISHING_SIGNIFICANCES:
                continue
            if row.get("variantType") != "GeneVariant" or row.get("variantCount") != "1":
                continue
            assertion = CivicAssertion(
                assertion_id=row.get("assertionId") or "",
                status=row.get("status") or "",
                significance=row.get("significance") or "",
                disease=row.get("disease") or "",
                gene=(row.get("gene") or "").upper(),
                variant=row.get("variant") or "",
                caid=row.get("caid") or "",
            )
            if assertion.caid:
                by_caid.setdefault(assertion.caid, []).append(assertion)
            match = SINGLE_RESIDUE_SUBSTITUTION.match(assertion.variant)
            if match and assertion.gene:
                by_change.setdefault((assertion.gene, assertion.variant), []).append(assertion)
                by_residue.setdefault((assertion.gene, match.group(1) + match.group(2)), []).append(assertion)
    return CivicIndex(
        by_caid={key: tuple(value) for key, value in by_caid.items()},
        by_change={key: tuple(value) for key, value in by_change.items()},
        by_residue={key: tuple(value) for key, value in by_residue.items()},
    )


def find_os1_assertions(gene: str, one_letter_change: str | None, caid: str | None) -> list[dict[str, str]]:
    """Assertions establishing the same variant (CAID) or the same amino-acid change (gene + change)."""
    index = load_civic_index()
    found: dict[str, dict[str, str]] = {}
    if caid:
        for assertion in index.by_caid.get(caid, ()):
            found[assertion.assertion_id] = assertion.to_matched_data("caid")
    if one_letter_change:
        for assertion in index.by_change.get((gene.upper(), one_letter_change), ()):
            found.setdefault(assertion.assertion_id, assertion.to_matched_data("protein_change"))
    return sorted(found.values(), key=lambda item: int(item["assertionId"].removeprefix("AID") or 0))


def find_om4_assertions(gene: str, one_letter_change: str | None) -> list[dict[str, str]]:
    """Assertions establishing a different missense change at the same residue."""
    match = SINGLE_RESIDUE_SUBSTITUTION.match(one_letter_change or "")
    if match is None:
        return []
    residue = match.group(1) + match.group(2)
    return [
        assertion.to_matched_data("residue")
        for assertion in load_civic_index().by_residue.get((gene.upper(), residue), ())
        if assertion.variant != one_letter_change
    ]
