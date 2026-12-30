"""Tests for SBS2 on a truncating loss-of-function variant in an oncogene.

A truncated protein cannot be constitutively activating, so a loss-of-function
result in an oncogene shows no oncogenic effect. Restricted to nonsense and
frameshift: a missense loss-of-function measures reduced activity, which is
weaker ground. See functional-data-design.md section 6.4.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from app.models.annotated_variant import AnnotatedVariant, BasicAnnotation
from app.models.normalized_variant import NormalizedVariant
from app.services.evidence import assay_scope, functional


CLINMAVE_HEADER = (
    "Identifier,Chrom,Position,Ref/Alt,Gene name,Score,Dataset ID,"
    "Molecular consequence,Functional description,Phenotype,"
    "Functional classification,Publication\n"
)

# BRAF is an unambiguous OncoKB oncogene; SRC likewise. ATM is a TSG, used as
# the control that the new branch does not disturb the tumour-suppressor rules.
ONCOGENE = "BRAF"
TRANSCRIPT = "NM_004333.6"


def _clinmave_row(classification: str) -> str:
    return (
        f"{TRANSCRIPT}({ONCOGENE}):c.1397G>T (p.Gly466Val),chr7,140781602,C/A,"
        f"{ONCOGENE},-1.0,ds-test,Nonsense,Reduced function,"
        f"test phenotype,{classification},99999999"
    )


@pytest.fixture
def cache(monkeypatch: pytest.MonkeyPatch, tmp_path: Path):
    """A one-row ClinMAVE cache for ONCOGENE, on a publication the scope table ignores."""

    def _install(classification: str) -> None:
        directory = tmp_path / "clinmave"
        directory.mkdir(exist_ok=True)
        payload = (CLINMAVE_HEADER + _clinmave_row(classification) + "\n").encode("utf-8")
        (directory / f"variants.{ONCOGENE}.csv.gz").write_bytes(gzip.compress(payload))
        monkeypatch.setattr(functional, "CLINMAVE_DATA_DIR", directory)
        monkeypatch.setattr(functional, "CLINMAVE_SUPPLEMENT_DATA_DIR", tmp_path / "absent")
        functional._GENE_INDEX_CACHE.clear()
        functional._GENOMIC_INDEX_CACHE = None

    yield _install
    functional._GENE_INDEX_CACHE.clear()
    functional._GENOMIC_INDEX_CACHE = None
    assay_scope.reset_cache()


def _annotated(consequence: str | None) -> AnnotatedVariant:
    normalized = NormalizedVariant.model_validate(
        {
            "submitted_variant": f"{TRANSCRIPT}:c.1397G>T",
            "normalization": {
                "source": "test",
                "queried_variant": f"{TRANSCRIPT}:c.1397G>T",
            },
            "geneSymbol": ONCOGENE,
            "transcript_hgvs": {"mane_select_b38": f"{TRANSCRIPT}:c.1397G>T"},
        }
    )
    return AnnotatedVariant(
        normalizedVariant=normalized,
        annotationStatus="complete",
        basicAnnotation=(
            None if consequence is None else BasicAnnotation(mostSevereConsequence=consequence)
        ),
    )


@pytest.mark.parametrize("consequence", sorted(functional.NULL_CONSEQUENCES))
def test_truncating_loss_of_function_in_an_oncogene_applies_sbs2(cache, consequence) -> None:
    cache(functional.CLASSIFICATION_LOF)
    result = functional.build_functional_evidence(_annotated(consequence))
    assert result.status == "applied"
    assert result.evidenceCode == "SBS2"
    assert result.score == -4
    assert "cannot be constitutively" in result.evidenceStatement


@pytest.mark.parametrize(
    "consequence",
    ["missense_variant", "synonymous_variant", "splice_acceptor_variant", "inframe_deletion", None],
)
def test_non_truncating_loss_of_function_in_an_oncogene_still_scores_zero(
    cache, consequence
) -> None:
    cache(functional.CLASSIFICATION_LOF)
    result = functional.build_functional_evidence(_annotated(consequence))
    assert result.status == "applied"
    assert result.evidenceCode is None
    assert result.score == 0
    assert "no functional evidence rule is applied" in result.evidenceStatement


def test_the_consequence_does_not_change_the_other_oncogene_rules(cache) -> None:
    """A truncating variant must not turn a gain-of-function or normal call into SBS2 twice."""
    cache(functional.CLASSIFICATION_GOF)
    gof = functional.build_functional_evidence(_annotated("stop_gained"))
    assert (gof.evidenceCode, gof.score) == ("OS2", 4)

    cache(functional.CLASSIFICATION_NORMAL)
    normal = functional.build_functional_evidence(_annotated("stop_gained"))
    assert (normal.evidenceCode, normal.score) == ("SBS2", -4)
    assert "functionally normal" in normal.evidenceStatement
