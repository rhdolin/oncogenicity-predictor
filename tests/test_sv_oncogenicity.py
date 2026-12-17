"""SV oncogenicity endpoint (sv-oncogenicity-design.md). Network calls are mocked."""

from __future__ import annotations

import logging

import pytest
from fastapi.testclient import TestClient

from app.main import app
from app.main import RedactSvQueryStringFilter
from app.services import sv_oncogenicity as sv
from app.services.sv_oncogenicity import GeneHit, GenomicsServerError, TranscriptStructure, parse_vcf_row


client = TestClient(app)
GENE_STUDIED = "48018-6"
LOF_RULE = "tsg-loss-of-function"
AMPLIFICATION_RULE = "oncogene-amplification"
TEMP_SYSTEM = "https://oncogenicity-predictor.example/fhir/CodeSystem/temp-codes"

# Synthetic transcripts (0-based, half-open), real gene symbols for OncoKB roles.
# APC (TSG), + strand: 4 exons, coding sequence 1050..4200.
APC_TX = TranscriptStructure(
    transcript="NM_000038.6",
    strand="+",
    cds_start=1050,
    cds_end=4200,
    exons=((1000, 1100), (2000, 2200), (3000, 3300), (4000, 4500)),
)
# ERBB2 and NTRK1 (oncogenes), + strand.
ERBB2_TX = TranscriptStructure("NM_004448.4", "+", 10100, 11500, ((10000, 10500), (11000, 12000)))
NTRK1_TX = TranscriptStructure("NM_002529.4", "+", 20100, 21500, ((20000, 20500), (21000, 22000)))

# PTEN (TSG), + strand, far enough from the chromosome start for an SV to contain it with its 5 kb flanks.
PTEN_TX = TranscriptStructure("NM_000314.8", "+", 50500, 59000, ((50000, 51000), (54000, 55000), (58000, 60000)))

GENES = {
    "APC": ("5", GeneHit("APC", 1000, 4500, ("NM_000038.6",), "HGNC:583"), APC_TX),
    "ERBB2": ("17", GeneHit("ERBB2", 10000, 12000, ("NM_004448.4",), "HGNC:3430"), ERBB2_TX),
    "NTRK1": ("1", GeneHit("NTRK1", 20000, 22000, ("NM_002529.4",), "HGNC:8031"), NTRK1_TX),
    "OR4F5": ("1", GeneHit("OR4F5", 30000, 31000, ("NM_001005484.2",), "HGNC:14825"), None),
    "PTEN": ("10", GeneHit("PTEN", 50000, 60000, ("NM_000314.8",), "HGNC:9588"), PTEN_TX),
}


@pytest.fixture
def network(monkeypatch: pytest.MonkeyPatch):
    """Genes are those whose span intersects the queried region; VEP terms are scripted per gene."""
    state = {
        "find_calls": [], "structure_calls": [], "vep_lines": [], "vep_terms": {},
        "vep_error": None, "find_error": None, "structure_error": None,
    }

    def fake_find_genes(chromosome, start, end, build):
        state["find_calls"].append((chromosome, start, end, build))
        if state["find_error"]:
            raise state["find_error"]
        return [
            hit for chrom, hit, _ in GENES.values() if chrom == chromosome and hit.start < end and start < hit.end
        ]

    def fake_structure(transcript, build):
        state["structure_calls"].append(transcript.split(".")[0])
        if state["structure_error"]:
            raise state["structure_error"]
        for _, _, tx in GENES.values():
            if tx is not None and tx.transcript.split(".")[0] == transcript.split(".")[0]:
                return tx
        return None

    def fake_vep(lines, build):
        state["vep_lines"].extend(lines)
        if state["vep_error"]:
            raise state["vep_error"]
        return {
            line.split()[2]: {APC_TX.transcript.split(".")[0]: state["vep_terms"].get(line.split()[2], [])}
            for line in lines
        }

    monkeypatch.setattr(sv, "find_genes", fake_find_genes)
    monkeypatch.setattr(sv, "get_transcript_structure", fake_structure)
    monkeypatch.setattr(sv, "fetch_consequence_terms", fake_vep)
    return state


def _observations(response) -> list[dict]:
    assert response.status_code == 200, response.text
    body = response.json()
    assert body["resourceType"] == "Bundle"
    return [entry["resource"] for entry in body["entry"]]


def _component(observation: dict, code: str):
    for component in observation["component"]:
        if component["code"]["coding"][0]["code"] == code:
            return component
    return None


def _by_gene(observations: list[dict]) -> dict[str, dict]:
    return {_gene(obs): obs for obs in observations}


def _gene(observation: dict) -> str:
    return _component(observation, GENE_STUDIED)["valueCodeableConcept"]["coding"][0]["display"]


def _rule(observation: dict, rule: str) -> bool | str | None:
    """True or False when the rule was tested; "unknown" when there wasn't enough information; None if not tested."""
    component = _component(observation, rule)
    if component is None:
        return None
    if "dataAbsentReason" in component:
        return component["dataAbsentReason"]["coding"][0]["code"]
    return component["valueBoolean"]


def _classification(observation: dict) -> tuple[str, str]:
    interpretation = observation["interpretation"][0]
    return interpretation["coding"][0]["code"], interpretation["text"]


def _get(vcf: str, tumor_type: str | None = None, build: str = "GRCh38"):
    params = {"build": build, "vcf": vcf}
    if tumor_type:
        params["tumorType"] = tumor_type
    return client.get("/predictSVOncogenicity", params=params)


# --- rules --------------------------------------------------------------------------------------


def test_apc_deep_deletion_is_possibly_oncogenic(network) -> None:
    obs = _by_gene(_observations(_get("chr5 1500 . T <DEL> . PASS SVTYPE=DEL;END=3100;CN=0")))["APC"]
    code, text = _classification(obs)
    assert code == "possibly-oncogenic"
    assert "deletion removes coding sequence" in text
    assert _rule(obs, LOF_RULE) is True
    statement = _component(obs, LOF_RULE)["interpretation"][0]["text"]
    assert statement == "The deletion removes coding sequence of NM_000038.6."
    assert obs["code"]["coding"][0]["code"] == "sv-oncogenicity-prediction"
    assert obs["method"]["coding"][0]["code"] == "oncogenicity-predictor"


def test_erbb2_amplification_in_colorectal_cancer_is_possibly_oncogenic(network) -> None:
    row = "chr17 9000 . G <CNV> . PASS SVTYPE=CNV;END=13000;CN=8"
    obs = _by_gene(_observations(_get(row, "Colorectal Cancer")))["ERBB2"]
    assert _classification(obs)[0] == "possibly-oncogenic"
    assert _rule(obs, AMPLIFICATION_RULE) is True
    assert _component(obs, AMPLIFICATION_RULE)["interpretation"][0]["text"] == (
        "The gain includes all of ERBB2's coding sequence (NM_004448.4), at copy number 8, and amplification of ERBB2 "
        "is listed as a driver of Colorectal Cancer in the Cancer Genome Interpreter catalog."
    )
    assert _rule(obs, LOF_RULE) is False
    assert _component(obs, LOF_RULE)["interpretation"][0]["text"] == "ERBB2 isn't a tumor suppressor in OncoKB."
    assert {"url": "https://oncogenicity-predictor.example/fhir/StructureDefinition/tumor-type",
            "valueString": "Colorectal Cancer"} in obs["extension"]


def test_gain_of_part_of_the_coding_sequence_is_not_amplification(network) -> None:
    row = "chr17 10500 . G <CNV> . PASS SVTYPE=CNV;END=13000;CN=8"
    obs = _by_gene(_observations(_get(row, "Colorectal Cancer")))["ERBB2"]
    assert _rule(obs, AMPLIFICATION_RULE) is False
    assert _component(obs, AMPLIFICATION_RULE)["interpretation"][0]["text"] == (
        "The gain doesn't include all of ERBB2's coding sequence (NM_004448.4)."
    )


def test_erbb2_amplification_without_tumor_type_is_vus_not_enough_information(network) -> None:
    obs = _by_gene(_observations(_get("chr17 9000 . G <CNV> . PASS SVTYPE=CNV;END=13000;CN=8")))["ERBB2"]
    code, text = _classification(obs)
    assert code == "vus"
    assert "not enough information" in text and "No tumor type" in text
    assert _rule(obs, AMPLIFICATION_RULE) == "unknown"
    assert "No tumor type" in _component(obs, AMPLIFICATION_RULE)["dataAbsentReason"]["text"]


def test_ntrk1_gain_in_nsclc_is_vus_because_cgi_does_not_list_it(network) -> None:
    row = "chr1 19000 . G <CNV> . PASS SVTYPE=CNV;END=23000;CN=6"
    obs = _by_gene(_observations(_get(row, "Non-Small Cell Lung Cancer")))["NTRK1"]
    code, text = _classification(obs)
    assert code == "vus"
    assert "rules don't apply" in text
    assert "Amplification of NTRK1 isn't listed as a driver of Non-Small Cell Lung Cancer" in text


def test_three_prime_utr_only_deletion_of_tsg_is_vus(network) -> None:
    network["vep_terms"]["APC"] = ["3_prime_UTR_variant"]
    obs = _by_gene(_observations(_get("chr5 4300 . T <DEL> . PASS SVTYPE=DEL;END=4500")))["APC"]
    assert _classification(obs)[0] == "vus"
    assert _rule(obs, LOF_RULE) is False


def test_inversion_with_both_breakpoints_in_one_intron_is_vus(network) -> None:
    network["vep_terms"]["APC"] = ["intron_variant"]
    obs = _by_gene(_observations(_get("chr5 1200 . T <INV> . PASS SVTYPE=INV;END=1800")))["APC"]
    assert _classification(obs)[0] == "vus"


def test_inversion_with_one_breakpoint_in_intron_and_one_outside_gene_is_possibly_oncogenic(network) -> None:
    obs = _by_gene(_observations(_get("chr5 1500 . T <INV> . PASS SVTYPE=INV;END=6000")))["APC"]
    code, text = _classification(obs)
    assert code == "possibly-oncogenic"
    assert "one breakpoint between the start and stop codons" in text


def test_inversion_queries_genes_over_the_whole_inverted_segment(network) -> None:
    _get("chr5 1500 . T <INV> . PASS SVTYPE=INV;END=60000000")
    assert network["find_calls"] == [("5", 0, 60005000, "GRCh38")]


def test_non_cancer_gene_is_vus_not_a_cancer_gene(network) -> None:
    obs = _by_gene(_observations(_get("chr1 29500 . T <DEL> . PASS SVTYPE=DEL;END=31500")))["OR4F5"]
    code, text = _classification(obs)
    assert code == "vus" and "not a cancer gene" in text
    assert _rule(obs, LOF_RULE) is False and _rule(obs, AMPLIFICATION_RULE) is False
    assert _component(obs, LOF_RULE)["interpretation"][0]["text"] == "OR4F5 isn't a tumor suppressor in OncoKB."
    assert _component(obs, AMPLIFICATION_RULE)["interpretation"][0]["text"] == "OR4F5 isn't an oncogene in OncoKB."


def test_non_cancer_genes_get_no_vep_call(network) -> None:
    _get("chr1 29500 . T <DEL> . PASS SVTYPE=DEL;END=31500")
    assert network["vep_lines"] == []


def test_deletion_whose_cipos_crosses_an_exon_edge_is_vus_not_enough_information(network) -> None:
    obs = _by_gene(_observations(_get("chr5 1500 . T <DEL> . PASS SVTYPE=DEL;END=1900;CIEND=0,200")))["APC"]
    code, text = _classification(obs)
    assert code == "vus" and "not enough information" in text and "Imprecise breakpoints" in text


def test_deletion_whose_cipos_stays_in_an_intron_is_classified_from_reported_breakpoint(network) -> None:
    obs = _by_gene(_observations(_get("chr5 1500 . T <DEL> . PASS SVTYPE=DEL;END=2100;CIPOS=-100,100")))["APC"]
    assert _classification(obs)[0] == "possibly-oncogenic"


def test_plain_dup_is_treated_as_tandem_frameshift_with_nmd(network) -> None:
    # Duplicates exon 2 (200 coding bases): frameshift; the shift is upstream of the penultimate exon's last 50 nt.
    obs = _by_gene(_observations(_get("chr5 1500 . T <DUP> . PASS SVTYPE=DUP;END=2500")))["APC"]
    code, text = _classification(obs)
    assert code == "possibly-oncogenic" and "tandem duplication adds 200 coding bases" in text


def test_frameshifting_insertion_uses_svlen(network) -> None:
    obs = _by_gene(_observations(_get("chr5 2100 . T <INS> . PASS SVTYPE=INS;SVLEN=7")))["APC"]
    assert _classification(obs)[0] == "possibly-oncogenic"
    assert network["vep_lines"] == ["5 2100 APC N <INS> . . SVTYPE=INS"]


def test_insertion_in_coding_sequence_without_length_is_vus_not_enough_information(network) -> None:
    obs = _by_gene(_observations(_get("chr5 2100 . T <INS> . PASS SVTYPE=INS")))["APC"]
    code, text = _classification(obs)
    assert code == "vus" and "no known length" in text


def test_vep_lof_term_fires_when_coordinates_do_not(network) -> None:
    network["vep_terms"]["APC"] = ["splice_donor_variant", "intron_variant"]
    obs = _by_gene(_observations(_get("chr5 1200 . T <INV> . PASS SVTYPE=INV;END=1800")))["APC"]
    code, text = _classification(obs)
    assert code == "possibly-oncogenic" and "VEP gives splice_donor_variant" in text


def test_vep_unavailable_falls_back_to_coordinate_checks(network) -> None:
    network["vep_error"] = sv.VepRegionError("HTTP 503 after 4 attempts")
    obs = _by_gene(_observations(_get("chr5 1500 . T <DEL> . PASS SVTYPE=DEL;END=3100")))["APC"]
    code, text = _classification(obs)
    assert code == "possibly-oncogenic" and "VEP was unavailable" in text


def test_genomics_server_failure_returns_502(network) -> None:
    network["find_error"] = GenomicsServerError("/utilities/find-the-gene: HTTP 503 after 3 attempts")
    response = _get("chr5 1500 . T <DEL> . PASS SVTYPE=DEL;END=3100")
    assert response.status_code == 502


def test_transcript_the_server_does_not_have_is_no_coordinates_not_a_failure(network) -> None:
    # The genomics server answers HTTP 400 for a transcript it doesn't have; only that gene lacks coordinates
    network["structure_error"] = sv.GenomicsServerRefusal("/utilities/get-feature-coordinates: HTTP 400")
    obs = _by_gene(_observations(_get("chr5 1500 . T <DEL> . PASS SVTYPE=DEL;END=3100")))["APC"]
    assert _rule(obs, LOF_RULE) == "unknown"
    assert "No reliable transcript coordinates for APC" in _component(obs, LOF_RULE)["dataAbsentReason"]["text"]


def test_transcript_coordinates_unavailable_returns_502_not_a_vus(network) -> None:
    # A server outage while fetching a transcript fails the request, so it is never stored as a prediction
    network["structure_error"] = GenomicsServerError("/utilities/get-feature-coordinates: HTTP 503 after 3 attempts")
    response = _get("chr5 1500 . T <DEL> . PASS SVTYPE=DEL;END=3100")
    assert response.status_code == 502
    assert "Genomics server unavailable" in response.json()["detail"]


def test_vcf_coordinates_are_converted_to_zero_based_for_a_deletion(network) -> None:
    row = "chr5\t1500\t.\tT\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=3100"
    parsed = parse_vcf_row(row)
    assert (parsed.chromosome, parsed.start, parsed.end) == ("5", 1500, 3100)
    _observations(_get(row))
    assert network["find_calls"] == [("5", 0, 8100, "GRCh38")]
    assert network["vep_lines"] == ["5 1500 APC N <DEL> . . SVTYPE=DEL;END=3100"]


def test_cnv_loss_is_sent_to_vep_as_deletion(network) -> None:
    _get("5 1500 . T <CNV> . PASS SVTYPE=CNV;END=3100;CN=1")
    assert network["vep_lines"] == ["5 1500 APC N <DEL> . . SVTYPE=DEL;END=3100"]


def test_post_returns_one_bundle_for_all_rows(network) -> None:
    response = client.post(
        "/predictSVOncogenicity",
        json={
            "build": "GRCh38",
            "tumorType": "Colorectal Cancer",
            "vcf": [
                "chr17 9000 . G <CNV> . PASS SVTYPE=CNV;END=13000;CN=8",
                "chr5 1500 . T <DEL> . PASS SVTYPE=DEL;END=3100;CN=0",
            ],
        },
    )
    genes = [_gene(obs) for obs in _observations(response)]
    assert genes == ["ERBB2", "APC"]


def test_observation_echoes_submitted_row_and_build(network) -> None:
    row = "chr5\t1500\trow-7\tT\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=3100;CN=0"
    obs = _by_gene(_observations(_get(row, "Colorectal Cancer")))["APC"]
    assert obs["extension"][0] == {
        "url": "https://oncogenicity-predictor.example/fhir/StructureDefinition/submitted-variant",
        "valueString": row,
    }

    def coded(system: str, code: str, display: str) -> dict:
        return {"coding": [{"system": system, "code": code, "display": display}]}

    loinc, hgnc = "http://loinc.org", "http://www.genenames.org/geneId"
    assert obs["component"] == [
        {
            "code": coded(loinc, "48018-6", "Gene studied [ID]"),
            "valueCodeableConcept": coded(hgnc, "HGNC:583", "APC"),
        },
        {
            "code": coded(loinc, "62374-4", "Human reference sequence assembly version"),
            "valueCodeableConcept": coded(loinc, "LA26806-2", "GRCh38"),
        },
        {
            "code": {
                **coded(TEMP_SYSTEM, "tsg-loss-of-function", "Loss of function in a tumor suppressor"),
                "text": "Loss of function in a tumor suppressor",
            },
            "valueBoolean": True,
            "interpretation": [{"text": "The deletion removes coding sequence of NM_000038.6."}],
        },
        {
            "code": {
                **coded(TEMP_SYSTEM, "oncogene-amplification", "Amplification of an oncogene"),
                "text": "Amplification of an oncogene",
            },
            "valueBoolean": False,
            "interpretation": [{"text": "APC isn't an oncogene in OncoKB."}],
        },
    ]
    assert all("interpretation" not in component for component in obs["component"][:2])


def test_id_column_stays_out_of_logs_and_vep(network, caplog: pytest.LogCaptureFixture) -> None:
    caplog.set_level(logging.DEBUG)
    network["vep_error"] = sv.VepRegionError("HTTP 503")
    ok = _get("chr5 1500 PATIENT-12345 T <DEL> . PASS SVTYPE=DEL;END=3100")
    bad = _get("chr5 1500 PATIENT-12345 T <DEL> . PASS SVTYPE=DEL")
    assert ok.status_code == 200 and bad.status_code == 400
    assert "PATIENT-12345" not in bad.text
    # The test client's own request log (httpx) is not the server's; every server-side record is checked.
    server_records = [record for record in caplog.records if not record.name.startswith("httpx")]
    assert all("PATIENT-12345" not in record.getMessage() for record in server_records)
    assert all("PATIENT-12345" not in line for line in network["vep_lines"])


def test_access_log_drops_sv_query_string() -> None:
    record = logging.LogRecord(
        "uvicorn.access", logging.INFO, __file__, 0, '%s - "%s %s HTTP/%s" %d',
        ("1.2.3.4:5", "GET", "/predictSVOncogenicity?build=GRCh38&vcf=chr5%201500%20PATIENT-12345", "1.1", 200),
        None,
    )
    RedactSvQueryStringFilter().filter(record)
    assert "PATIENT-12345" not in record.getMessage()
    assert "/predictSVOncogenicity?[redacted]" in record.getMessage()

    other = logging.LogRecord(
        "uvicorn.access", logging.INFO, __file__, 0, '%s - "%s %s HTTP/%s" %d',
        ("1.2.3.4:5", "GET", "/predictOncogenicity?variant=NM_004119.3", "1.1", 200), None,
    )
    RedactSvQueryStringFilter().filter(other)
    assert "variant=NM_004119.3" in other.getMessage()
    assert any(isinstance(f, RedactSvQueryStringFilter) for f in logging.getLogger("uvicorn.access").filters)


# --- validation ---------------------------------------------------------------------------------

INVALID_ROWS = {
    "breakend": ("chr5 1500 . T N]chr2:123] . PASS SVTYPE=BND", "breakend (BND) rows are not supported"),
    "bnd svtype": ("chr5 1500 . T <DEL> . PASS SVTYPE=BND;END=3100", "breakend (BND) rows are not supported"),
    "format columns": ("chr5 1500 . T <DEL> . PASS SVTYPE=DEL;END=3100 GT 0/1", "not FORMAT or sample columns"),
    "too few columns": ("chr5 1500 . T <DEL> . PASS", "the 8 fixed VCF columns are required"),
    "deletion without end": ("chr5 1500 . T <DEL> . PASS SVTYPE=DEL", "END is required for SVTYPE DEL"),
    "cnv without cn": ("chr5 1500 . T <CNV> . PASS SVTYPE=CNV;END=3100", "CN is required for SVTYPE CNV"),
    "end before pos": ("chr5 1500 . T <DEL> . PASS SVTYPE=DEL;END=1000", "END 1000 is before POS 1500"),
    "non-numeric cn": ("chr5 1500 . T <DEL> . PASS SVTYPE=DEL;END=3100;CN=high", "CN 'high' is not a number"),
    "chrM": ("chrM 1500 . T <DEL> . PASS SVTYPE=DEL;END=3100", "chrM (M or MT) is not supported"),
    "MT": ("MT 1500 . T <DEL> . PASS SVTYPE=DEL;END=3100", "chrM (M or MT) is not supported"),
    "bad cipos": ("chr5 1500 . T <DEL> . PASS SVTYPE=DEL;END=3100;CIPOS=10,20", "must have a <= 0 <= b"),
    "bad chromosome": ("chr99 1500 . T <DEL> . PASS SVTYPE=DEL;END=3100", "not a supported chromosome"),
    "bad ref": ("chr5 1500 . X <DEL> . PASS SVTYPE=DEL;END=3100", "REF 'X'"),
    "no svtype, literal alt": ("chr5 1500 . T TA . PASS END=3100", "SVTYPE is required in INFO"),
    "no svtype, symbolic alt": ("chr5 1500 . T <DEL> . PASS END=3100", "SVTYPE is required in INFO"),
}


@pytest.mark.parametrize("name", sorted(INVALID_ROWS))
def test_invalid_rows_return_400_with_no_network_calls(network, name: str) -> None:
    row, message = INVALID_ROWS[name]
    response = _get(row)
    assert response.status_code == 400
    assert message in response.json()["detail"]
    assert network["find_calls"] == [] and network["vep_lines"] == []


def test_invalid_build_and_tumor_type_are_rejected(network) -> None:
    assert _get("chr5 1500 . T <DEL> . PASS SVTYPE=DEL;END=3100", build="hg19").status_code == 422
    assert _get("chr5 1500 . T <DEL> . PASS SVTYPE=DEL;END=3100", tumor_type="Lung").status_code == 422
    assert network["find_calls"] == []


def test_post_with_bad_rows_fails_whole_request_and_lists_every_bad_row(network) -> None:
    response = client.post(
        "/predictSVOncogenicity",
        json={
            "build": "GRCh38",
            "vcf": [
                "chr5 1500 . T <DEL> . PASS SVTYPE=DEL;END=3100",
                "chr5 1500 . T N]chr2:123] . PASS SVTYPE=BND",
                "chrM 1500 . T <DEL> . PASS SVTYPE=DEL;END=3100",
            ],
        },
    )
    assert response.status_code == 400
    detail = response.json()["detail"]
    assert "VCF row 2 breakend (BND) rows are not supported" in detail
    assert "VCF row 3 chrM (M or MT) is not supported" in detail
    assert "VCF row 1" not in detail
    assert network["find_calls"] == []


def test_missing_optional_values_are_valid() -> None:
    sv = parse_vcf_row("chr5 1500 . T <DUP> . . SVTYPE=DUP;END=3100")
    assert (sv.start, sv.end, sv.copy_number, sv.cipos) == (1500, 3100, None, None)
    sv = parse_vcf_row("chr5 1500 . T TACGTAC . . SVTYPE=INS")
    assert (sv.start, sv.end, sv.insertion_length) == (1500, 1500, 6)


def test_alt_is_ignored_except_for_literal_insertion_length() -> None:
    sv = parse_vcf_row("chr5 1500 . T <DEL> . PASS SVTYPE=CNV;END=3100;CN=1")
    assert (sv.sv_type, sv.copy_number) == ("CNV", 1)
    sv = parse_vcf_row("chr5 1500 . T <DEL>,<DUP> . . SVTYPE=DUP;END=3100")
    assert sv.sv_type == "DUP"
    sv = parse_vcf_row("chr5 1500 . T <INS> . . SVTYPE=INS")
    assert sv.insertion_length is None


# --- reference data -----------------------------------------------------------------------------


def test_cgi_catalog_splits_comma_separated_codes_and_ignores_pan_cancer(tmp_path, monkeypatch) -> None:
    genes = tmp_path / "cgi.tsv"
    genes.write_text(
        "gene\talteration\tcancer_acronym\tsource\n"
        "GENEA\tamplification\tCOREAD,HC\tcgc\n"
        "GENEB\tamplification\tCANCER\tcgc\n"
        "GENEC\tdeletion\tCOREAD\tcgc\n",
        encoding="utf-8",
    )
    monkeypatch.setattr(sv, "CGI_GENES_PATH", genes)
    sv.load_cgi_amplification_codes.cache_clear()
    try:
        hc = sv.cgi_tumor_codes("Hepatocellular Carcinoma")
        assert sv.cgi_lists_amplification("GENEA", hc)
        assert not sv.cgi_lists_amplification("GENEB", hc)
        assert not sv.cgi_lists_amplification("GENEC", sv.cgi_tumor_codes("Colorectal Cancer"))
        assert sv.cgi_tumor_codes("Retinoblastoma") is None
    finally:
        sv.load_cgi_amplification_codes.cache_clear()


def test_transcript_falls_back_to_mane_when_oncokb_has_no_refseq(monkeypatch) -> None:
    requested = []
    monkeypatch.setattr(sv, "oncokb_transcript", lambda gene, build: None)
    monkeypatch.setattr(
        sv, "get_transcript_structure", lambda transcript, build: requested.append(transcript)
    )
    sv._transcript_structure(GeneHit("FHIT", 0, 10, ("NM_002012.4",)), "GRCh38")
    assert requested == ["NM_002012.4"]


# --- Lookups skipped when a rule doesn't need them --------------------------------------------------------------


def test_duplication_containing_whole_tsg_is_not_lof_without_vep_or_transcript(network) -> None:
    obs = _by_gene(_observations(_get("chr10 40000 . N <DUP> . PASS SVTYPE=DUP;END=70000")))["PTEN"]
    code, text = _classification(obs)
    assert code == "vus" and "rules don't apply" in text
    assert _rule(obs, LOF_RULE) is False
    assert "duplicating a whole gene isn't a loss of function" in _component(obs, LOF_RULE)["interpretation"][0]["text"]
    assert network["vep_lines"] == []
    assert "NM_000314" not in network["structure_calls"]


def test_duplication_with_breakpoint_near_tsg_still_uses_vep_and_transcript(network) -> None:
    # The start is within 5 kb of PTEN, so the gene isn't contained with its flanks
    obs = _by_gene(_observations(_get("chr10 47000 . N <DUP> . PASS SVTYPE=DUP;END=70000")))["PTEN"]
    assert _rule(obs, LOF_RULE) is False
    assert any(" PTEN " in f" {line} " for line in network["vep_lines"])
    assert "NM_000314" in network["structure_calls"]


def test_imprecise_duplication_that_may_not_contain_tsg_still_uses_vep(network) -> None:
    # Contained at the reported breakpoints, but not at the far end of the start's interval
    _observations(_get("chr10 44000 . N <DUP> . PASS SVTYPE=DUP;END=70000;CIPOS=0,2000"))
    assert any(" PTEN " in f" {line} " for line in network["vep_lines"])


def test_deletion_containing_whole_tsg_is_lof_without_vep_or_transcript(network) -> None:
    obs = _by_gene(_observations(_get("chr10 40000 . N <DEL> . PASS SVTYPE=DEL;END=70000")))["PTEN"]
    assert _classification(obs)[0] == "possibly-oncogenic"
    assert _rule(obs, LOF_RULE) is True
    assert _component(obs, LOF_RULE)["interpretation"][0]["text"] == "The deletion removes all of PTEN."
    assert network["vep_lines"] == []
    assert "NM_000314" not in network["structure_calls"]


def test_whole_gene_deletion_needs_no_transcript_coordinates(network) -> None:
    # Even with the genomics server down for transcripts (e.g. BRCA2 in a 25 Mb deletion), the gene is lost
    network["structure_error"] = GenomicsServerError("/utilities/get-feature-coordinates: HTTP 503 after 3 attempts")
    obs = _by_gene(_observations(_get("chr10 40000 . N <DEL> . PASS SVTYPE=DEL;END=70000")))["PTEN"]
    assert _rule(obs, LOF_RULE) is True


def test_copy_number_loss_containing_whole_tsg_is_lof(network) -> None:
    obs = _by_gene(_observations(_get("chr10 40000 . N <CNV> . PASS SVTYPE=CNV;END=70000;CN=1")))["PTEN"]
    assert _rule(obs, LOF_RULE) is True
    assert _component(obs, LOF_RULE)["interpretation"][0]["text"] == "The copy number loss includes all of PTEN."
    assert "NM_000314" not in network["structure_calls"]


def test_gain_without_copy_number_fetches_no_oncogene_transcript(network) -> None:
    obs = _by_gene(_observations(_get("chr17 9000 . N <DUP> . PASS SVTYPE=DUP;END=13000", "Breast Cancer")))["ERBB2"]
    assert _rule(obs, AMPLIFICATION_RULE) == "unknown"
    assert "copy number is unknown" in _component(obs, AMPLIFICATION_RULE)["dataAbsentReason"]["text"]
    assert "NM_004448" not in network["structure_calls"]


# --- Unreliable coding coordinates from the genomics server ---------------------------------------------------


def _bcl9_record(cds_start: int) -> dict:
    # BCL9 NM_004326.4 on GRCh37: the server's coding start was 4427249, outside the transcript
    return {
        "transcript": "NM_004326.4",
        "build37Strand": "+",
        "build37CDSStart": cds_start,
        "build37CDSEnd": 147096760,
        "exons": [
            {"exonNumber": 1, "build37Coordinates": "NC_000001.10:147013270-147013600"},
            {"exonNumber": 2, "build37Coordinates": "NC_000001.10:147083376-147098017"},
        ],
    }


def test_coding_start_outside_exons_is_not_used(monkeypatch) -> None:
    monkeypatch.setattr(sv, "_get_json", lambda path, params: [_bcl9_record(4427249)])
    assert sv.get_transcript_structure("NM_004326.4", "GRCh37") is None


def test_coding_start_inside_an_exon_is_used(monkeypatch) -> None:
    monkeypatch.setattr(sv, "_get_json", lambda path, params: [_bcl9_record(147083634)])
    tx = sv.get_transcript_structure("NM_004326.4", "GRCh37")
    assert tx is not None and (tx.cds_start, tx.cds_end) == (147083634, 147096760)


def test_coding_start_in_an_intron_is_not_used(monkeypatch) -> None:
    monkeypatch.setattr(sv, "_get_json", lambda path, params: [_bcl9_record(147050000)])
    assert sv.get_transcript_structure("NM_004326.4", "GRCh37") is None


def test_gene_without_reliable_coordinates_is_vus_not_enough_information(network, monkeypatch) -> None:
    chrom, hit, _ = GENES["ERBB2"]
    monkeypatch.setitem(GENES, "ERBB2", (chrom, hit, None))
    row = "chr17 9000 . G <CNV> . PASS SVTYPE=CNV;END=13000;CN=8"
    obs = _by_gene(_observations(_get(row, "Colorectal Cancer")))["ERBB2"]
    code, text = _classification(obs)
    assert code == "vus" and "not enough information" in text
    reason = _component(obs, AMPLIFICATION_RULE)["dataAbsentReason"]["text"]
    assert "No reliable transcript coordinates for ERBB2." in reason


# --- Why loss of function wasn't found ------------------------------------------------------------------------
# APC_TX coding parts: 1050-1100, 2000-2200, 3000-3300, 4000-4200; exons end at 4500.


def _lof_text(row: str) -> str:
    obs = _by_gene(_observations(_get(row)))["APC"]
    assert _rule(obs, LOF_RULE) is False
    return _component(obs, LOF_RULE)["interpretation"][0]["text"]


@pytest.mark.parametrize("row, expected", [
    ("chr5 4300 . T <DEL> . PASS SVTYPE=DEL;END=4500",
     "The deletion lies 100 bases outside the coding sequence of NM_000038.6. VEP finds no loss of function."),
    ("chr5 4300 . T <CNV> . PASS SVTYPE=CNV;END=4500;CN=1",
     "The copy number loss lies 100 bases outside the coding sequence of NM_000038.6."),
    ("chr5 4300 . T <DEL> . PASS SVTYPE=DEL;END=4500;CIPOS=-50,0",
     "The deletion lies 50 bases outside the coding sequence of NM_000038.6."),
    ("chr5 4200 . T <DEL> . PASS SVTYPE=DEL;END=4500",
     "The deletion borders the coding sequence of NM_000038.6 without reaching it."),
    ("chr5 1200 . T <INV> . PASS SVTYPE=INV;END=1800",
     "Both breakpoints of the inversion are in the same intron of NM_000038.6, so no coding sequence is inverted."),
    ("chr5 4300 . T <INV> . PASS SVTYPE=INV;END=4400",
     "The inversion lies 100 bases outside the coding sequence of NM_000038.6."),
    ("chr5 1500 . T <INS> . PASS SVTYPE=INS;SVLEN=7",
     "The insertion lies 400 bases outside the coding sequence of NM_000038.6."),
    ("chr5 2100 . T <INS> . PASS SVTYPE=INS;SVLEN=6",
     "The 6-base insertion keeps the frame of NM_000038.6."),
    ("chr5 4100 . T <INS> . PASS SVTYPE=INS;SVLEN=7",
     "The 7-base insertion shifts the frame of NM_000038.6, but NMD isn't predicted (it's in the last exon"),
    ("chr5 1200 . T <DUP> . PASS SVTYPE=DUP;END=1800",
     "The duplication lies 100 bases outside the coding sequence of NM_000038.6."),
    ("chr5 2500 . T <DUP> . PASS SVTYPE=DUP;END=3500",
     "The tandem duplication adds 300 coding bases to NM_000038.6, keeping the frame."),
    ("chr5 3900 . T <DUP> . PASS SVTYPE=DUP;END=4100",
     "The tandem duplication adds 100 coding bases to NM_000038.6, shifting the frame, but NMD isn't predicted"),
    ("chr5 4100 . T <DUP> . PASS SVTYPE=DUP;END=5000",
     "The duplication extends beyond NM_000038.6, so a complete copy of the transcript remains."),
])
def test_not_met_loss_of_function_says_why(network, row: str, expected: str) -> None:
    assert expected in _lof_text(row)


def test_not_met_loss_of_function_notes_vep_unavailable(network) -> None:
    network["vep_error"] = sv.VepRegionError("down")
    text = _lof_text("chr5 4300 . T <DEL> . PASS SVTYPE=DEL;END=4500")
    assert text.endswith("outside the coding sequence of NM_000038.6. VEP was unavailable; coordinate checks only.")


# --- Genes an inversion flips whole ---------------------------------------------------------------------------


def test_oncogene_inside_an_inversion_is_vus_intact(network) -> None:
    obs = _by_gene(_observations(_get("chr1 5000 . T <INV> . PASS SVTYPE=INV;END=40000")))["NTRK1"]
    code, text = _classification(obs)
    assert text == (
        "VUS: rules don't apply. NTRK1 isn't a tumor suppressor in OncoKB. An inversion isn't a copy number gain."
    )
    assert _rule(obs, LOF_RULE) is False and _rule(obs, AMPLIFICATION_RULE) is False
    assert _component(obs, AMPLIFICATION_RULE)["interpretation"][0]["text"] == "An inversion isn't a copy number gain."
    assert "NM_002529" not in network["structure_calls"]


def test_tsg_inside_an_inversion_is_not_lof_without_vep_or_transcript(network) -> None:
    obs = _by_gene(_observations(_get("chr10 40000 . N <INV> . PASS SVTYPE=INV;END=70000")))["PTEN"]
    code, text = _classification(obs)
    assert code == "vus" and "rules don't apply" in text
    assert _rule(obs, LOF_RULE) is False
    assert "without breaking it, so the gene is intact" in _component(obs, LOF_RULE)["interpretation"][0]["text"]
    assert network["vep_lines"] == []
    assert "NM_000314" not in network["structure_calls"]


def test_tsg_an_imprecise_inversion_may_break_is_still_assessed(network) -> None:
    # Contains PTEN with its flanks at the reported breakpoints, but not at the far end of the start's interval
    obs = _by_gene(_observations(_get("chr10 44000 . N <INV> . PASS SVTYPE=INV;END=70000;CIPOS=0,2000")))["PTEN"]
    assert "without breaking it" not in _classification(obs)[1]
    assert "NM_000314" in network["structure_calls"]


def test_tsg_inside_an_inversion_reports_both_rules(network) -> None:
    obs = _by_gene(_observations(_get("chr10 40000 . N <INV> . PASS SVTYPE=INV;END=70000")))["PTEN"]
    assert _classification(obs)[1] == (
        "VUS: rules don't apply. The inversion contains all of PTEN without breaking it, so the gene is intact. "
        "PTEN isn't an oncogene in OncoKB."
    )
    assert _rule(obs, AMPLIFICATION_RULE) is False


def test_copy_number_loss_of_an_oncogene_is_not_a_gain(network) -> None:
    obs = _by_gene(_observations(_get("chr17 9000 . G <CNV> . PASS SVTYPE=CNV;END=13000;CN=1")))["ERBB2"]
    assert _component(obs, AMPLIFICATION_RULE)["interpretation"][0]["text"] == "Copy number 1 is a loss, not a gain."


# --- Genomics server retries --------------------------------------------------------------------------------


def test_busy_genomics_server_is_retried_with_longer_waits(monkeypatch) -> None:
    statuses = [503, 503, 200]
    sleeps: list[float] = []

    class Response:
        def __init__(self, status_code):
            self.status_code = status_code

        def json(self):
            return {"ok": True}

    monkeypatch.setattr(sv.httpx, "get", lambda url, params, timeout: Response(statuses.pop(0)))
    monkeypatch.setattr(sv.time, "sleep", sleeps.append)
    assert sv._get_json("/utilities/get-feature-coordinates", {}) == {"ok": True}
    assert sleeps == [2.0, 5.0]


def test_genomics_server_still_busy_after_retries_raises(monkeypatch) -> None:
    sleeps: list[float] = []
    monkeypatch.setattr(sv.httpx, "get", lambda url, params, timeout: type("R", (), {"status_code": 503})())
    monkeypatch.setattr(sv.time, "sleep", sleeps.append)
    with pytest.raises(GenomicsServerError, match="HTTP 503 after 4 attempts"):
        sv._get_json("/utilities/get-feature-coordinates", {})
    assert sleeps == [2.0, 5.0, 10.0]
