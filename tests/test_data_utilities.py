"""Tests for the curated-data snapshot utilities (network calls are stubbed)."""

from __future__ import annotations

import csv
import gzip
from pathlib import Path

import pytest

from app.services.utilities import (
    civic_assertions_downloader as civic,
    clingen_om1_seed_builder as om1_builder,
    clinmave_downloader as clinmave,
    data_manifest,
    hotspot_supplement_builder as hotspots,
    oncokb_gene_list,
)


ONCOKB_HEADER = "Hugo Symbol\tEntrez Gene ID\tGene Type\n"


def _write_oncokb(path: Path, rows: list[tuple[str, str, str]]) -> Path:
    path.write_text(ONCOKB_HEADER + "".join(f"{s}\t{e}\t{t}\n" for s, e, t in rows), encoding="utf-8")
    return path


# --- data_manifest ---------------------------------------------------------


def test_gzip_bytes_is_deterministic_and_round_trips() -> None:
    data = b"Identifier,Gene name\nx,TP53\n"
    assert data_manifest.gzip_bytes(data) == data_manifest.gzip_bytes(data)
    assert gzip.decompress(data_manifest.gzip_bytes(data)) == data


def test_write_bytes_if_changed(tmp_path: Path) -> None:
    path = tmp_path / "a.txt"
    assert data_manifest.write_bytes_if_changed(path, b"one") is True
    assert data_manifest.write_bytes_if_changed(path, b"one") is False
    assert data_manifest.write_bytes_if_changed(path, b"two") is True
    assert path.read_bytes() == b"two"


# --- OncoKB gene list ------------------------------------------------------


def test_read_role_genes_keeps_only_role_gene_types(tmp_path: Path) -> None:
    path = _write_oncokb(
        tmp_path / "oncokb.tsv",
        [
            ("KRAS", "3845", "ONCOGENE"),
            ("TP53", "7157", "TSG"),
            ("GATA3", "2625", "ONCOGENE_AND_TSG"),
            ("ACTB", "60", "INSUFFICIENT_EVIDENCE"),
            ("FOO", "1", "NEITHER"),
            ("BAR", "2", ""),
        ],
    )
    assert oncokb_gene_list.read_role_gene_symbols(path) == ["GATA3", "KRAS", "TP53"]
    kras = next(g for g in oncokb_gene_list.read_role_genes(path) if g.symbol == "KRAS")
    assert kras.entrez_gene_id == 3845


# --- ClinMAVE downloader ---------------------------------------------------


def _clinmave_export(gene: str, *classifications: str) -> bytes:
    lines = ["Identifier,Gene name,Functional classification,Dataset ID"]
    lines += [f"NM_1.1({gene}):c.{i}A>G,{gene},{c},d{i}" for i, c in enumerate(classifications, 1)]
    return ("\n".join(lines) + "\n").encode()


KRAS_V1 = _clinmave_export("KRAS", "Gain-of-function")
KRAS_V2 = _clinmave_export("KRAS", "Gain-of-function", "Functionally normal")
TP53_V1 = _clinmave_export("TP53", "Loss-of-function")


class _FakeClinMave:
    def __init__(self, genes: set[str], exports: dict[str, bytes]) -> None:
        self.genes = genes
        self.exports = exports
        self.fetched: list[str] = []

    def fetch_clinmave_genes(self) -> set[str]:
        return self.genes

    def fetch_gene_csv(self, gene: str) -> bytes:
        self.fetched.append(gene)
        return self.exports[gene]


def test_clinmave_panel_rule_is_clinmave_genes_with_oncokb_roles(tmp_path: Path) -> None:
    oncokb = _write_oncokb(
        tmp_path / "oncokb.tsv",
        [("KRAS", "3845", "ONCOGENE"), ("TP53", "7157", "TSG"), ("ACTB", "60", "INSUFFICIENT_EVIDENCE")],
    )
    assert clinmave.panel_genes({"KRAS", "ACTB", "ACE2"}, oncokb) == ["KRAS"]


def test_clinmave_full_run_writes_gzip_manifest_and_is_noop_when_unchanged(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    oncokb = _write_oncokb(tmp_path / "oncokb.tsv", [("KRAS", "3845", "ONCOGENE"), ("TP53", "7157", "TSG")])
    out = tmp_path / "clinmave"
    out.mkdir()
    (out / "variants.OLD.csv.gz").write_bytes(b"stale")
    (out / "genes.txt").write_text("OLD\n")
    fake = _FakeClinMave({"KRAS", "TP53", "ACE2"}, {"KRAS": KRAS_V1, "TP53": TP53_V1})
    monkeypatch.setattr(clinmave, "ClinMaveClient", lambda timeout_seconds: fake)
    monkeypatch.setattr(clinmave, "today_iso", lambda: "2026-01-01")

    assert clinmave.main(["--out-dir", str(out), "--oncokb-file", str(oncokb)]) == 0
    assert sorted(p.name for p in out.iterdir()) == [
        "SOURCE.md",
        "download-manifest.csv",
        "genes.txt",  # not written by the downloader any more; not deleted either
        "variants.KRAS.csv.gz",
        "variants.TP53.csv.gz",
    ]
    assert gzip.decompress((out / "variants.KRAS.csv.gz").read_bytes()) == KRAS_V1
    rows = list(csv.DictReader((out / "download-manifest.csv").open()))
    assert [(r["gene"], r["snapshotDate"], r["status"]) for r in rows] == [
        ("KRAS", "2026-01-01", "ok"),
        ("TP53", "2026-01-01", "ok"),
    ]
    assert "Genes: 2" in (out / "SOURCE.md").read_text()

    # A later refresh with identical data keeps the original snapshot dates.
    monkeypatch.setattr(clinmave, "today_iso", lambda: "2026-02-01")
    before = (out / "download-manifest.csv").read_bytes()
    assert clinmave.main(["--out-dir", str(out), "--oncokb-file", str(oncokb)]) == 0
    assert (out / "download-manifest.csv").read_bytes() == before

    # Changed data gets the new snapshot date.
    fake.exports["KRAS"] = KRAS_V2
    assert clinmave.main(["--out-dir", str(out), "--oncokb-file", str(oncokb)]) == 0
    rows = {r["gene"]: r for r in csv.DictReader((out / "download-manifest.csv").open())}
    assert rows["KRAS"]["snapshotDate"] == "2026-02-01"
    assert rows["TP53"]["snapshotDate"] == "2026-01-01"


def test_clinmave_skips_genes_not_in_clinmave_without_exporting(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    out = tmp_path / "clinmave"
    fake = _FakeClinMave({"KRAS"}, {"KRAS": KRAS_V1})
    monkeypatch.setattr(clinmave, "ClinMaveClient", lambda timeout_seconds: fake)
    assert clinmave.main(["--out-dir", str(out), "--gene", "KRAS", "--gene", "NOTAGENE"]) == 0
    assert fake.fetched == ["KRAS"]
    rows = list(csv.DictReader((out / "download-manifest.csv").open()))
    assert [r["gene"] for r in rows] == ["KRAS"]


# --- OM1 builder: extracted ranges -----------------------------------------


def _seed_row(gene: str, status: str, raw: str, start: str = "", end: str = "", notes_prefix: str = "") -> dict[str, str]:
    row = {field: "" for field in om1_builder.SEED_FIELDNAMES}
    row.update(
        geneSymbol=gene,
        maneTranscript="NM_1.1",
        maneProtein="NP_1.1",
        rowStatus=status,
        startResidue=start,
        endResidue=end,
        source="ClinGen CSPEC",
        sourceVersion="2.0",
        notes=f"{notes_prefix}rowStatus={status} | extraction=ai_assisted_verified | rawDescription={raw}",
    )
    return row


RAW = "Met by variants in the MYPPPY domain (residues 134-139)."


def test_apply_extracted_ranges_replaces_missing_boundaries_row_when_text_matches() -> None:
    seed = [_seed_row("CTLA4", "missing_boundaries", RAW), _seed_row("KRAS", "ready", "x", "12", "12")]
    extracted = [_seed_row("CTLA4", "ready", RAW, "134", "139")]
    merged, flags = om1_builder.apply_extracted_ranges(seed, extracted)
    assert flags == []
    ctla4 = [r for r in merged if r["geneSymbol"] == "CTLA4"]
    assert [(r["rowStatus"], r["startResidue"], r["endResidue"]) for r in ctla4] == [("ready", "134", "139")]


def test_apply_extracted_ranges_flags_changed_clingen_text() -> None:
    seed = [_seed_row("CTLA4", "missing_boundaries", RAW + " Reworded.")]
    extracted = [_seed_row("CTLA4", "ready", RAW, "134", "139")]
    merged, flags = om1_builder.apply_extracted_ranges(seed, extracted)
    assert len(flags) == 1 and "CTLA4" in flags[0]
    assert [r["rowStatus"] for r in merged] == ["missing_boundaries"]


def test_apply_extracted_ranges_flags_numbers_not_in_text() -> None:
    seed = [_seed_row("CTLA4", "missing_boundaries", RAW)]
    extracted = [_seed_row("CTLA4", "ready", RAW, "134", "140")]
    merged, flags = om1_builder.apply_extracted_ranges(seed, extracted)
    assert any("140 not found" in flag for flag in flags)
    assert [r["rowStatus"] for r in merged] == ["missing_boundaries"]


def test_committed_extracted_ranges_pass_verification() -> None:
    rows = om1_builder.read_extracted_ranges(om1_builder.DEFAULT_EXTRACTED_RANGES_FILE)
    assert rows
    assert [error for row in rows for error in om1_builder.verify_extracted_row(row)] == []


# --- hotspot supplement ----------------------------------------------------


def test_hotspot_supplement_counts_unique_patients_and_applies_threshold() -> None:
    def mutation(study_patient: str, change: str) -> dict:
        return {"entrezGeneId": 2322, "proteinChange": change, "patientId": study_patient}

    responses = {
        "study_a": [mutation(f"P-{i}", "D835Y") for i in range(8)] + [mutation("P-0", "D835Y"), mutation("x1", "D835H")],
        "study_b": [mutation(f"P-{i}", "D835Y") for i in range(6, 12)]  # P-6, P-7 shared with study_a
        + [mutation(f"x{i}", "D835V") for i in range(3)]
        + [mutation("y1", "V592_D593insX")],  # not a single-residue change
    }

    def post(url: str, body: dict) -> list[dict]:
        study = url.split("/molecular-profiles/")[1].split("_mutations")[0]
        return responses[study]

    change, residue, _ = hotspots.count_patients({2322: "FLT3"}, post, cohorts=("study_a", "study_b"))
    assert len(change[("FLT3", "D835Y")]) == 12  # P-0..P-11, deduplicated across studies
    assert len(residue[("FLT3", "D835")]) == 12 + 1 + 3  # + x1 (study_a) + x0..x2 (study_b)
    rows = hotspots.build_rows(change, residue, min_change_patients=10)
    assert rows == [
        {"gene": "FLT3", "residue": "D835", "protein_change": "D835Y", "residue_patients": "16", "change_patients": "12"}
    ]


# --- CIViC assertions -------------------------------------------------------


def _assertion(aid: int, status: str, significance: str, variants: list[dict]) -> dict:
    return {
        "id": aid,
        "status": status,
        "significance": significance,
        "assertionDirection": "SUPPORTS",
        "disease": {"name": "Acute Myeloid Leukemia"},
        "molecularProfile": {"name": "FLT3 D835Y", "variants": variants},
    }


def test_civic_snapshot_paginates_and_keeps_accepted_and_submitted() -> None:
    gene_variant = {"__typename": "GeneVariant", "name": " D835Y ", "alleleRegistryId": "CA126347", "feature": {"name": "FLT3"}}
    pages = [
        {"data": {"assertions": {"pageInfo": {"hasNextPage": True, "endCursor": "c1"}, "nodes": [
            _assertion(216, "SUBMITTED", "ONCOGENIC", [gene_variant]),
            _assertion(9, "REJECTED", "ONCOGENIC", [gene_variant]),
        ]}}},
        {"data": {"assertions": {"pageInfo": {"hasNextPage": False, "endCursor": None}, "nodes": [
            _assertion(30, "ACCEPTED", "LIKELY_BENIGN", [gene_variant]),
        ]}}},
    ]
    calls: list[dict] = []

    def post(payload: dict) -> dict:
        calls.append(payload["variables"])
        return pages[len(calls) - 1]

    rows = civic.assertions_to_rows(civic.fetch_assertions(post))
    assert [c["after"] for c in calls] == [None, "c1"]
    assert [(r["assertionId"], r["status"], r["significance"]) for r in rows] == [
        ("AID30", "ACCEPTED", "LIKELY_BENIGN"),
        ("AID216", "SUBMITTED", "ONCOGENIC"),
    ]
    assert rows[1]["variant"] == "D835Y" and rows[1]["caid"] == "CA126347" and rows[1]["gene"] == "FLT3"


# --- refresh command --------------------------------------------------------

from app.services.utilities import refresh_data  # noqa: E402


def test_refresh_reports_changed_unchanged_and_failed_sources(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    changing = tmp_path / "changing.txt"
    stable = tmp_path / "stable.txt"
    stable.write_text("same")
    manifest = tmp_path / "changing.manifest.json"

    def change(argv):
        changing.write_text("new data")
        data_manifest.write_manifest(manifest, {"snapshotDate": "2026-12-04"})
        return 0

    def fail(argv):
        raise RuntimeError("upstream down")

    sources = [
        refresh_data.Source(
            "a", "Source A", change, [changing, manifest], manifest,
            count=lambda: len(changing.read_text()) if changing.exists() else None,
        ),
        refresh_data.Source("b", "Source B", lambda argv: 0, [stable]),
        refresh_data.Source("c", "Source C", fail, [tmp_path / "missing.txt"]),
    ]
    monkeypatch.setattr(refresh_data, "SOURCES", sources)
    summary_path = tmp_path / "summary.md"

    assert refresh_data.main(["--summary-file", str(summary_path)]) == 1
    summary = summary_path.read_text()
    assert "**Source A**, snapshot 2026-12-04: 2 file(s) changed" in summary
    assert "- Source A refreshed (snapshot 2026-12-04)." in summary
    assert "Source B" not in summary
    assert "**Source C**: RuntimeError: upstream down" in summary
    assert "ClinGen OM1 domain table" in summary  # reminder for sources not refreshed automatically
    assert "- Source A: none → 8 rows" in summary


def test_refresh_with_no_changes_says_so(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    stable = tmp_path / "stable.txt"
    stable.write_text("same")
    monkeypatch.setattr(refresh_data, "SOURCES", [refresh_data.Source("b", "Source B", lambda argv: 0, [stable])])
    summary_path = tmp_path / "summary.md"
    assert refresh_data.main(["--summary-file", str(summary_path)]) == 0
    assert "No data changed." in summary_path.read_text()


def test_refresh_sources_run_oncokb_first() -> None:
    assert [source.key for source in refresh_data.SOURCES] == ["oncokb", "clinmave", "civic", "hotspotSupplement"]


# --- sanity gate --------------------------------------------------------------


def test_check_row_count_rejects_empty_and_sharp_drops() -> None:
    data_manifest.check_row_count(80, 100, "x")  # exactly 20% fewer is allowed
    data_manifest.check_row_count(5, None, "x")  # no previous snapshot
    with pytest.raises(data_manifest.DataValidationError, match="no rows"):
        data_manifest.check_row_count(0, None, "x")
    with pytest.raises(data_manifest.DataValidationError, match="more than 20% fewer"):
        data_manifest.check_row_count(79, 100, "x")


def test_clinmave_gate_keeps_previous_file_on_format_change(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    out = tmp_path / "clinmave"
    fake = _FakeClinMave({"KRAS"}, {"KRAS": KRAS_V1})
    monkeypatch.setattr(clinmave, "ClinMaveClient", lambda timeout_seconds: fake)
    assert clinmave.main(["--out-dir", str(out), "--gene", "KRAS"]) == 0
    before = (out / "variants.KRAS.csv.gz").read_bytes()

    fake.exports["KRAS"] = b"Identifier,Gene,Classification\nx,KRAS,GOF\n"  # renamed columns
    assert clinmave.main(["--out-dir", str(out), "--gene", "KRAS"]) == 1
    assert (out / "variants.KRAS.csv.gz").read_bytes() == before
    row = next(csv.DictReader((out / "download-manifest.csv").open()))
    assert row["status"].startswith("error:validation") and "Functional classification" in row["status"]


def test_clinmave_gate_refuses_shrunken_panel_before_removing_files(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    oncokb = _write_oncokb(
        tmp_path / "oncokb.tsv", [(f"G{i}", str(i), "ONCOGENE") for i in range(10)]
    )
    out = tmp_path / "clinmave"
    exports = {f"G{i}": _clinmave_export(f"G{i}", "Gain-of-function") for i in range(10)}
    fake = _FakeClinMave(set(exports), exports)
    monkeypatch.setattr(clinmave, "ClinMaveClient", lambda timeout_seconds: fake)
    assert clinmave.main(["--out-dir", str(out), "--oncokb-file", str(oncokb)]) == 0

    fake.genes = {"G0", "G1"}  # gene list endpoint suddenly returns far fewer genes
    assert clinmave.main(["--out-dir", str(out), "--oncokb-file", str(oncokb)]) == 1
    assert len(list(out.glob("variants.*.csv.gz"))) == 10  # nothing removed


def test_oncokb_gate_rejects_missing_columns_and_lost_roles(tmp_path: Path) -> None:
    previous = _write_oncokb(tmp_path / "oncokb.tsv", [(f"G{i}", str(i), "TSG") for i in range(10)])
    good = (ONCOKB_HEADER + "".join(f"G{i}\t{i}\tTSG\n" for i in range(10))).encode()
    oncokb_gene_list.validate_gene_list(good, previous)
    with pytest.raises(data_manifest.DataValidationError, match="Gene Type"):
        oncokb_gene_list.validate_gene_list(b"Hugo Symbol\tEntrez Gene ID\tRole\nG0\t0\tTSG\n", previous)
    lost_roles = (ONCOKB_HEADER + "".join(f"G{i}\t{i}\tNEITHER\n" for i in range(10))).encode()
    with pytest.raises(data_manifest.DataValidationError, match="role genes"):
        oncokb_gene_list.validate_gene_list(lost_roles, previous)


def test_hotspot_supplement_gate_rejects_empty_cohort(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    oncokb = _write_oncokb(tmp_path / "oncokb.tsv", [("FLT3", "2322", "ONCOGENE")])
    monkeypatch.setattr(hotspots, "post_json", lambda url, body, timeout_seconds=0: [])
    with pytest.raises(data_manifest.DataValidationError, match="no qualifying mutation records"):
        hotspots.main(["--out", str(tmp_path / "supp.csv"), "--oncokb-file", str(oncokb)])
    assert not (tmp_path / "supp.csv").exists()
