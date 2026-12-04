"""VEP retry, Retry-After handling, and failure-cause recording (docs/v2-design.md section 5.5)."""

from __future__ import annotations

import httpx
import pytest

from app.services.annotation import variant_annotator


QUERIES = ["NC_000013.11:g.28027222A>C", "NM_004119.3:c.2073T>G"]
RECORD = {"most_severe_consequence": "missense_variant", "transcript_consequences": []}


def _response(status: int, json_body=None, headers: dict | None = None) -> httpx.Response:
    request = httpx.Request("GET", "https://rest.ensembl.org/vep/human/hgvs/x")
    return httpx.Response(status, json=json_body, headers=headers or {}, request=request)


@pytest.fixture
def vep(monkeypatch: pytest.MonkeyPatch):
    """Stub httpx.get with a per-query script of responses/exceptions; record sleeps instead of sleeping."""
    state = {"script": {}, "calls": [], "sleeps": []}

    def fake_get(url, **kwargs):
        query = next(q for q in QUERIES if url.endswith(variant_annotator.quote(q, safe="")))
        state["calls"].append(query)
        outcome = state["script"][query].pop(0)
        if isinstance(outcome, Exception):
            raise outcome
        return outcome

    monkeypatch.setattr(variant_annotator.httpx, "get", fake_get)
    monkeypatch.setattr(variant_annotator.time, "sleep", lambda seconds: state["sleeps"].append(seconds))
    monkeypatch.setattr(variant_annotator, "_build_vep_query_candidates", lambda normalized_variant: list(QUERIES))
    monkeypatch.setenv("VEP_MAX_RETRIES", "2")
    monkeypatch.setenv("VEP_RETRY_DELAY_SECONDS", "0.5")
    monkeypatch.delenv("VEP_MIN_REQUEST_INTERVAL_SECONDS", raising=False)
    return state


def test_retries_429_honoring_retry_after_then_succeeds(vep) -> None:
    vep["script"] = {QUERIES[0]: [_response(429, {"error": "rate limited"}, {"Retry-After": "7"}), _response(200, [RECORD])]}
    assert variant_annotator.fetch_vep_annotation_record(None) == RECORD
    assert vep["calls"] == [QUERIES[0], QUERIES[0]]
    assert vep["sleeps"] == [7.0]


def test_retries_timeouts_and_server_errors_with_backoff(vep) -> None:
    vep["script"] = {QUERIES[0]: [httpx.ReadTimeout("slow"), _response(503), _response(200, [RECORD])]}
    assert variant_annotator.fetch_vep_annotation_record(None) == RECORD
    assert vep["sleeps"] == [0.5, 1.0]  # base delay x (attempt + 1)


def test_exhausted_retries_record_cause_per_query_form(vep) -> None:
    vep["script"] = {
        QUERIES[0]: [_response(503)] * 3,
        QUERIES[1]: [httpx.ConnectTimeout("t")] * 3,
    }
    with pytest.raises(variant_annotator.VariantAnnotationError) as excinfo:
        variant_annotator.fetch_vep_annotation_record(None)
    error = excinfo.value
    assert error.attempted_queries == QUERIES
    assert [(f.query, f.httpStatus, f.attempts) for f in error.failures] == [
        (QUERIES[0], 503, 3),
        (QUERIES[1], None, 3),
    ]
    assert error.failures[0].cause == "HTTP 503 after 3 attempts"
    assert error.failures[1].cause == "timeout (ConnectTimeout) after 3 attempts"
    assert "HTTP 503 after 3 attempts" in error.message


def test_non_retryable_status_moves_to_next_query_form_without_retry(vep) -> None:
    vep["script"] = {
        QUERIES[0]: [_response(400, {"error": "Unable to parse HGVS notation"})],
        QUERIES[1]: [_response(200, [RECORD])],
    }
    assert variant_annotator.fetch_vep_annotation_record(None) == RECORD
    assert vep["calls"] == QUERIES
    assert vep["sleeps"] == []


def test_failed_annotation_carries_failures_into_annotate_variant(vep) -> None:
    vep["script"] = {
        QUERIES[0]: [_response(400, {"error": "Unable to parse HGVS notation"})],
        QUERIES[1]: [_response(429)] * 3,
    }
    from app.models.normalized_variant import NormalizedVariant

    annotated = variant_annotator.annotate_variant(NormalizedVariant.model_construct())
    assert annotated.annotationStatus == "failed"
    assert annotated.annotationError is not None
    assert [f.cause for f in annotated.annotationError.failures] == [
        "HTTP 400 (Unable to parse HGVS notation)",
        "HTTP 429 after 3 attempts",
    ]



# --- CADD from the VEP CADD plugin only (docs/v2-design.md, CADD fix) ---------


def test_main_vep_request_enables_cadd_plugin_with_1_not_true() -> None:
    assert variant_annotator.VEP_MAIN_PARAMS["CADD"] == "1"
    assert variant_annotator.VEP_CADD_ONLY_PARAMS == {"content-type": "application/json", "CADD": "1"}


def test_cadd_plugin_values_are_used_directly(monkeypatch: pytest.MonkeyPatch) -> None:
    calls = []
    monkeypatch.setattr(variant_annotator, "_fetch_dedicated_cadd", lambda query: calls.append(query))
    rows = [{"transcript_id": "NM_1.1", "mane": ["MANE_Select"], "cadd_phred": 35, "cadd_raw": 6.83}]
    cadd = variant_annotator._resolve_cadd_annotation({"input": "q"}, rows)
    assert (cadd.phred, cadd.raw, cadd.source) == (35.0, 6.83, "cadd_plugin")
    assert calls == []


def test_dbnsfp_style_cadd_triggers_dedicated_cadd_only_request(monkeypatch: pytest.MonkeyPatch) -> None:
    requests = []

    def fake_fetch(query, params=variant_annotator.VEP_MAIN_PARAMS):
        requests.append((query, params))
        return {"transcript_consequences": [{"transcript_id": "ENST1", "cadd_phred": 34, "cadd_raw": 5.99}]}, None

    monkeypatch.setattr(variant_annotator, "_fetch_vep_record_for_query", fake_fetch)
    rows = [{"transcript_id": "NM_000546.6", "cadd_phred": 2.70031, "cadd_raw": "."}]  # dbNSFP-style
    cadd = variant_annotator._resolve_cadd_annotation({"input": "NC_000017.11:g.7673535C>G"}, rows)
    assert (cadd.phred, cadd.raw, cadd.source) == (34.0, 5.99, "cadd_plugin_dedicated_request")
    assert requests == [("NC_000017.11:g.7673535C>G", variant_annotator.VEP_CADD_ONLY_PARAMS)]


def test_cadd_unavailable_when_dedicated_request_has_no_plugin_output(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(
        variant_annotator,
        "_fetch_vep_record_for_query",
        lambda query, params=None: ({"transcript_consequences": [{"cadd_phred": 2.7, "cadd_raw": "."}]}, None),
    )
    cadd = variant_annotator._resolve_cadd_annotation({"input": "q"}, [])
    assert cadd.phred is None and cadd.source is None


def test_clinvar_title_protein_change_handles_indels_and_substitutions() -> None:
    from app.services.evidence.predictive import _find_os1_match, _title_protein_change

    assert _title_protein_change("NM_006218.4(PIK3CA):c.325GAA[1] (p.Glu110del)") == "E110del"
    assert _title_protein_change("NM_000546.6(TP53):c.1015G>T (p.Glu339Ter)") == "E339*"
    assert _title_protein_change("NM_000546.6(TP53):c.375+1G>A") is None
    summaries = {
        "1": {
            "title": "NM_006218.4(PIK3CA):c.325GAA[1] (p.Glu110del)",
            "protein_change": "E110del, E73del",
            "oncogenicity_classification": {"description": "Likely oncogenic"},
        }
    }
    assert _find_os1_match(summaries, "E110del")["uid"] == "1"
    assert _find_os1_match(summaries, "E73del") is None  # isoform alias, not the title change
