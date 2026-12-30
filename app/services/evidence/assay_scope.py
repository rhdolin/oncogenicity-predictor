"""What each functional study's results may be used for.

A ClinMAVE row says a variant was Gain-of-function, Loss-of-function or
Functionally normal *in the assay that study ran*. It does not say the readout
bears on oncogenicity. EGFR p.Leu858Arg is the worked example: three rows, all
``Functionally normal``, all agreeing, all measuring resistance to osimertinib
and afatinib in PC-9 cells. Scored at face value the variant comes out benign.

``data/clinmave_assay_scope.csv`` records, per publication and optionally per
gene and per phenotype, whether each of the three classifications may count.
Rows are one judgement each, made by reading the publication; the ``basis``
column carries the reason and ``read_level`` says whether the judgement came
from the abstract and assay description or from the full methods.

Resolution is most-specific-wins, scored ``(2 if gene else 0) + (1 if
phenotype else 0)``, so a gene override beats a phenotype override and both
beat the publication default. **A publication with no row at all keeps today's
behaviour: every result counts in both directions.** That default is why
``data/clinmave/SOURCE.md`` tells us to diff the publication list on every
refresh.

See ``functional-data-design.md`` section 6.1.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
ASSAY_SCOPE_PATH = REPO_ROOT / "data" / "clinmave_assay_scope.csv"

WILDCARD = "*"

CLASSIFICATION_NORMAL = "Functionally normal"
CLASSIFICATION_GOF = "Gain-of-function"
CLASSIFICATION_LOF = "Loss-of-function"

# Which column of the scope table governs which ClinMAVE classification.
_COLUMN_FOR_CLASSIFICATION = {
    CLASSIFICATION_GOF: "gof_counts",
    CLASSIFICATION_LOF: "lof_counts",
    CLASSIFICATION_NORMAL: "normal_counts",
}


@dataclass(frozen=True, slots=True)
class AssayScopeRule:
    """One row of the scope table."""

    publication: str
    gene: str
    phenotype: str
    gof_counts: bool
    lof_counts: bool
    normal_counts: bool
    read_level: str
    basis: str

    @property
    def specificity(self) -> int:
        return (2 if self.gene != WILDCARD else 0) + (1 if self.phenotype != WILDCARD else 0)

    def admits(self, classification: str) -> bool:
        column = _COLUMN_FOR_CLASSIFICATION.get(classification)
        if column is None:
            # An unrecognised classification is not something this table speaks to.
            return True
        return bool(getattr(self, column))


_RULES_CACHE: list[AssayScopeRule] | None = None


def _parse_flag(value: str | None) -> bool:
    return (value or "").strip().lower() == "yes"


def _load_rules() -> list[AssayScopeRule]:
    global _RULES_CACHE
    if _RULES_CACHE is not None:
        return _RULES_CACHE

    rules: list[AssayScopeRule] = []
    if ASSAY_SCOPE_PATH.exists():
        with ASSAY_SCOPE_PATH.open(newline="", encoding="utf-8-sig") as handle:
            for row in csv.DictReader(handle):
                publication = (row.get("pmid") or "").strip()
                if not publication:
                    continue
                rules.append(
                    AssayScopeRule(
                        publication=publication,
                        gene=(row.get("gene") or WILDCARD).strip().upper() or WILDCARD,
                        phenotype=(row.get("phenotype") or WILDCARD).strip() or WILDCARD,
                        gof_counts=_parse_flag(row.get("gof_counts")),
                        lof_counts=_parse_flag(row.get("lof_counts")),
                        normal_counts=_parse_flag(row.get("normal_counts")),
                        read_level=(row.get("read_level") or "").strip(),
                        basis=(row.get("basis") or "").strip(),
                    )
                )
    _RULES_CACHE = rules
    return rules


def reset_cache() -> None:
    """Drop the parsed table so the next lookup re-reads the file (tests)."""
    global _RULES_CACHE
    _RULES_CACHE = None


def find_rule(publication: str, gene: str, phenotype: str) -> AssayScopeRule | None:
    """The most specific rule governing this result, or None if the table is silent."""
    publication = (publication or "").strip()
    if not publication:
        return None
    gene = (gene or "").strip().upper()
    phenotype = (phenotype or "").strip()

    best: AssayScopeRule | None = None
    for rule in _load_rules():
        if rule.publication != publication:
            continue
        if rule.gene != WILDCARD and rule.gene != gene:
            continue
        if rule.phenotype != WILDCARD and rule.phenotype.casefold() != phenotype.casefold():
            continue
        if best is None or rule.specificity > best.specificity:
            best = rule
    return best


def admits(publication: str, gene: str, phenotype: str, classification: str) -> bool:
    """Whether this result may be scored. True when the table says nothing."""
    rule = find_rule(publication, gene, phenotype)
    if rule is None:
        return True
    return rule.admits(classification)
