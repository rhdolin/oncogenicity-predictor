"""Tests for the assay-scope table and the row filter it drives."""

from __future__ import annotations

from pathlib import Path

import pytest

from app.services.evidence import assay_scope, functional


SCOPE_HEADER = "pmid,gene,phenotype,gof_counts,lof_counts,normal_counts,read_level,basis\n"


def _write_scope(tmp_path: Path, rows: list[str]) -> Path:
    path = tmp_path / "clinmave_assay_scope.csv"
    path.write_text(SCOPE_HEADER + "".join(row + "\n" for row in rows), encoding="utf-8")
    return path


@pytest.fixture
def scope(monkeypatch: pytest.MonkeyPatch, tmp_path: Path):
    def _install(rows: list[str]) -> None:
        monkeypatch.setattr(assay_scope, "ASSAY_SCOPE_PATH", _write_scope(tmp_path, rows))
        assay_scope.reset_cache()

    yield _install
    assay_scope.reset_cache()


def _row(
    publication: str = "11111111",
    gene: str = "ATM",
    phenotype: str = "cell growth",
    classification: str = functional.CLASSIFICATION_LOF,
) -> functional.ClinMaveRow:
    return functional.ClinMaveRow(
        identifier=f"NM_000051.4({gene}):c.283C>T",
        transcript_hgvs="NM_000051.4:c.283C>T",
        gene=gene,
        functional_classification=classification,
        functional_description="",
        molecular_consequence="",
        phenotype=phenotype,
        dataset_id="dataset0001",
        score="",
        publication=publication,
    )


# --- resolution ------------------------------------------------------------


def test_publication_absent_from_table_admits_everything(scope) -> None:
    scope(["11111111,*,*,no,no,no,methods,excluded"])
    for classification in (
        functional.CLASSIFICATION_GOF,
        functional.CLASSIFICATION_LOF,
        functional.CLASSIFICATION_NORMAL,
    ):
        assert assay_scope.admits("99999999", "ATM", "cell growth", classification) is True


def test_missing_table_admits_everything(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    monkeypatch.setattr(assay_scope, "ASSAY_SCOPE_PATH", tmp_path / "absent.csv")
    assay_scope.reset_cache()
    try:
        assert assay_scope.admits("11111111", "ATM", "cell growth", functional.CLASSIFICATION_LOF)
    finally:
        assay_scope.reset_cache()


def test_direction_is_governed_independently(scope) -> None:
    scope(["11111111,*,*,yes,yes,no,methods,guide-level resolution cannot show inertness"])
    assert assay_scope.admits("11111111", "ATM", "x", functional.CLASSIFICATION_GOF) is True
    assert assay_scope.admits("11111111", "ATM", "x", functional.CLASSIFICATION_LOF) is True
    assert assay_scope.admits("11111111", "ATM", "x", functional.CLASSIFICATION_NORMAL) is False


def test_gene_override_beats_publication_default(scope) -> None:
    scope(
        [
            "11111111,*,*,no,no,no,methods,default is nothing counts",
            "11111111,JAK1,*,yes,yes,no,methods,signalling is the oncogenic mechanism",
        ]
    )
    assert assay_scope.admits("11111111", "MTOR", "x", functional.CLASSIFICATION_GOF) is False
    assert assay_scope.admits("11111111", "JAK1", "x", functional.CLASSIFICATION_GOF) is True


def test_gene_override_beats_phenotype_override(scope) -> None:
    scope(
        [
            "11111111,*,cisplatin sensitivity,no,no,no,abstract,drug response",
            "11111111,IDH1,*,yes,yes,yes,methods,2HG production",
        ]
    )
    assert (
        assay_scope.admits(
            "11111111", "IDH1", "cisplatin sensitivity", functional.CLASSIFICATION_NORMAL
        )
        is True
    )


def test_phenotype_override_beats_publication_default(scope) -> None:
    scope(
        [
            "11111111,*,*,yes,yes,yes,methods,default counts",
            "11111111,*,cisplatin sensitivity,no,no,no,abstract,drug response says nothing",
        ]
    )
    assert assay_scope.admits("11111111", "BRCA1", "cell growth", functional.CLASSIFICATION_NORMAL)
    assert not assay_scope.admits(
        "11111111", "BRCA1", "cisplatin sensitivity", functional.CLASSIFICATION_NORMAL
    )


def test_phenotype_match_ignores_case(scope) -> None:
    scope(["11111111,*,Cisplatin Sensitivity,no,no,no,abstract,drug response"])
    assert not assay_scope.admits(
        "11111111", "IDH1", "cisplatin sensitivity", functional.CLASSIFICATION_NORMAL
    )


def test_unrecognised_classification_is_not_governed(scope) -> None:
    scope(["11111111,*,*,no,no,no,methods,nothing counts"])
    assert assay_scope.admits("11111111", "ATM", "x", "Indeterminate") is True


def test_find_rule_returns_the_basis(scope) -> None:
    scope(["11111111,EGFR,*,no,no,no,methods,measures TKI resistance in PC-9 cells"])
    rule = assay_scope.find_rule("11111111", "EGFR", "anything")
    assert rule is not None
    assert rule.basis == "measures TKI resistance in PC-9 cells"
    assert rule.read_level == "methods"


# --- the row filter --------------------------------------------------------


def test_apply_assay_scope_splits_rows(scope) -> None:
    scope(["11111111,*,*,yes,yes,no,methods,normal results do not count"])
    rows = [
        _row(classification=functional.CLASSIFICATION_LOF),
        _row(classification=functional.CLASSIFICATION_NORMAL),
        _row(publication="99999999", classification=functional.CLASSIFICATION_NORMAL),
    ]
    admitted, excluded = functional._apply_assay_scope(rows)
    assert [row.functional_classification for row in admitted] == [
        functional.CLASSIFICATION_LOF,
        functional.CLASSIFICATION_NORMAL,
    ]
    assert admitted[1].publication == "99999999"
    assert len(excluded) == 1
    assert excluded[0].publication == "11111111"


def test_apply_assay_scope_can_exclude_everything(scope) -> None:
    scope(["11111111,*,*,no,no,no,methods,nothing counts"])
    admitted, excluded = functional._apply_assay_scope([_row(), _row()])
    assert admitted == []
    assert len(excluded) == 2


def test_apply_assay_scope_leaves_untabulated_rows_alone(scope) -> None:
    scope(["11111111,*,*,no,no,no,methods,nothing counts"])
    rows = [_row(publication="22222222"), _row(publication="33333333")]
    admitted, excluded = functional._apply_assay_scope(rows)
    assert admitted == rows
    assert excluded == []


# --- the shipped table -----------------------------------------------------


def test_shipped_table_parses_and_covers_the_known_exclusions() -> None:
    assay_scope.reset_cache()
    try:
        rules = assay_scope._load_rules()
        assert len(rules) > 0
        # EGFR in PMID 39533107 measures osimertinib/afatinib resistance: nothing counts.
        assert not assay_scope.admits(
            "39533107", "EGFR", "any phenotype", functional.CLASSIFICATION_NORMAL
        )
        # IDH1 cisplatin sensitivity says nothing; cellular fitness can still show loss.
        assert not assay_scope.admits(
            "33606977", "IDH1", "Cisplatin sensitivity", functional.CLASSIFICATION_NORMAL
        )
        assert assay_scope.admits(
            "33606977", "IDH1", "cellular fitness", functional.CLASSIFICATION_LOF
        )
        # The big T-cell screen: nothing by default, signalling genes in the positive
        # directions only.
        assert not assay_scope.admits(
            "38093011", "MTOR", "CD25", functional.CLASSIFICATION_GOF
        )
        assert assay_scope.admits("38093011", "JAK1", "CD25", functional.CLASSIFICATION_GOF)
        assert not assay_scope.admits(
            "38093011", "JAK1", "CD25", functional.CLASSIFICATION_NORMAL
        )
    finally:
        assay_scope.reset_cache()
