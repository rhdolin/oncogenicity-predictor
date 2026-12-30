"""Tests for the functional lane's GRCh38 coordinate fallback.

The transcript key cannot reach a variant with no MANE coding HGVS - a TERT
promoter variant resolves to no gene symbol at all - so supplement rows are
also indexed by coordinate. See functional-data-design.md section 4.8.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from app.services.evidence import assay_scope, functional


SUPPLEMENT_HEADER = (
    "Identifier,Chrom,Position,Ref/Alt,Gene name,Score,Dataset ID,"
    "Molecular consequence,Functional description,Phenotype,"
    "Functional classification,Publication\n"
)


def _write_supplement(directory: Path, gene: str, rows: list[str]) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    payload = (SUPPLEMENT_HEADER + "".join(row + "\n" for row in rows)).encode("utf-8")
    (directory / f"variants.{gene}.csv.gz").write_bytes(gzip.compress(payload))


@pytest.fixture
def supplement(monkeypatch: pytest.MonkeyPatch, tmp_path: Path):
    directory = tmp_path / "clinmave_supplement"

    def _install(gene: str, rows: list[str]) -> None:
        _write_supplement(directory, gene, rows)
        monkeypatch.setattr(functional, "CLINMAVE_SUPPLEMENT_DATA_DIR", directory)
        functional._GENOMIC_INDEX_CACHE = None
        functional._GENE_INDEX_CACHE.clear()

    yield _install
    functional._GENOMIC_INDEX_CACHE = None
    functional._GENE_INDEX_CACHE.clear()


# --- the key ---------------------------------------------------------------


@pytest.mark.parametrize(
    "chrom,position,ref_alt,expected",
    [
        ("chr5", "1295113", "G/A", ("chr5", 1295113, "G", "A")),
        ("5", "1295113", "G/A", ("chr5", 1295113, "G", "A")),
        ("chr5", "1295113", "g/a", ("chr5", 1295113, "G", "A")),
        ("chr5", "", "G/A", None),
        ("", "1295113", "G/A", None),
        ("chr5", "1295113", "GA", None),
        ("chr5", "not-a-number", "G/A", None),
        ("chr5", "1295113", "G/", None),
    ],
)
def test_genomic_key_normalisation(chrom, position, ref_alt, expected) -> None:
    assert functional._genomic_key(chrom, position, ref_alt) == expected


# --- the index -------------------------------------------------------------


def test_index_is_built_over_the_supplement(supplement) -> None:
    supplement(
        "TERT",
        [
            "NM_198253.3(TERT):c.-124C>T,5,1295113,G/A,TERT,2,ds1,,Increased,"
            '"Promoter activity (MPRA, log2 effect)",Gain-of-function,31395865',
        ],
    )
    index = functional._get_genomic_index()
    rows = index[("chr5", 1295113, "G", "A")]
    assert len(rows) == 1
    assert rows[0].gene == "TERT"
    assert rows[0].functional_classification == functional.CLASSIFICATION_GOF
    assert rows[0].publication == "31395865"


def test_rows_with_unusable_coordinates_are_skipped(supplement) -> None:
    supplement(
        "TERT",
        [
            "NM_198253.3(TERT):c.-124C>T,,,,TERT,2,ds1,,,phenotype,Gain-of-function,31395865",
            "NM_198253.3(TERT):c.-146C>T,5,1295135,G/A,TERT,2,ds1,,desc,phenotype,Gain-of-function,31395865",
        ],
    )
    assert list(functional._get_genomic_index()) == [("chr5", 1295135, "G", "A")]


def test_missing_supplement_directory_gives_an_empty_index(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.setattr(functional, "CLINMAVE_SUPPLEMENT_DATA_DIR", tmp_path / "absent")
    functional._GENOMIC_INDEX_CACHE = None
    try:
        assert functional._get_genomic_index() == {}
    finally:
        functional._GENOMIC_INDEX_CACHE = None


# --- the shipped supplement ------------------------------------------------


def test_shipped_supplement_reaches_the_horak_tert_promoter_variants() -> None:
    """The four TERT promoter variants Horak evaluated, by coordinate."""
    functional._GENOMIC_INDEX_CACHE = None
    try:
        index = functional._get_genomic_index()
        assert {row.gene for rows in index.values() for row in rows} == {"TERT", "IDH1"}

        for position, expected in [
            (1295113, functional.CLASSIFICATION_GOF),  # c.-124C>T
            (1295135, functional.CLASSIFICATION_GOF),  # c.-146C>T
        ]:
            rows = index.get(("chr5", position, "G", "A"))
            assert rows, f"no supplement rows at chr5:{position}"
            admitted, excluded = functional._apply_assay_scope(rows)
            assert admitted, f"chr5:{position} should keep its gain-of-function rows"
            assert {row.functional_classification for row in admitted} == {expected}
            assert excluded == []

        # c.-245T>C: no significant effect, and the scope table admits none of it,
        # which is how Horak read it - he applied no functional criterion.
        rows = index.get(("chr5", 1295234, "A", "G"))
        assert rows
        admitted, excluded = functional._apply_assay_scope(rows)
        assert admitted == []
        assert len(excluded) == len(rows)
    finally:
        functional._GENOMIC_INDEX_CACHE = None
        assay_scope.reset_cache()
