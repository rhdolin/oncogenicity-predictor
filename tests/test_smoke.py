from fastapi.testclient import TestClient
import pytest
from datetime import datetime
import httpx

from app.main import app
from app.models.annotated_variant import (
    AnnotatedVariant,
    AnnotationQueryFailure,
    BasicAnnotation,
    CaddAnnotation,
    TranscriptConsequence,
)
from app.models.normalized_variant import NormalizationMetadata, NormalizedVariant
from app.models.prediction import EvidenceResult, OncogenicityEvidence
from app.services.annotation import variant_annotator
from app.services.evidence import civic_assertions
from app.services.evidence import functional
from app.services.evidence import gene_roles
from app.services.evidence import hotspots
from app.services.evidence import om1
from app.services.evidence import op2
from app.services.evidence import predictive
from app.services.normalization import variant_normalizer
from app.services.scoring import apply_evidence_interaction_rules
import gzip
from app.version import ALGORITHM_VERSION


def _write_gzip_text(path, text: str, encoding: str = "utf-8") -> None:
    """Write a gzip-compressed text fixture (ClinMAVE files are stored as .csv.gz)."""
    path.write_bytes(gzip.compress(text.encode(encoding)))


REAL_FETCH_VEP_ANNOTATION_RECORD = variant_annotator.fetch_vep_annotation_record
REAL_LOAD_CIVIC_INDEX = civic_assertions.load_civic_index
REAL_PACE_NCBI_VARIATION_REQUEST = variant_normalizer._pace_ncbi_variation_request


FAKE_HOTSPOT_INDEX = hotspots.HotspotIndex(
    snv_by_gene={
        "FLT3": (
            hotspots.SnpHotspotRecord(
                gene="FLT3",
                position=691,
                ref_amino_acid="F",
                alt_amino_acid="L",
                mutation_count=75,
                variant_count=12,
            ),
        )
    },
    indel_by_gene={},
)

EMPTY_HOTSPOT_INDEX = hotspots.HotspotIndex(snv_by_gene={}, indel_by_gene={})


CLINGEN_SAMPLE_RECORD = {
    "@id": "http://reg.genome.network/allele/CA16602564",
    "genomicAlleles": [
        {
            "chromosome": "13",
            "coordinates": [
                {
                    "allele": "C",
                    "end": 28027222,
                    "referenceAllele": "A",
                    "start": 28027221,
                }
            ],
            "hgvs": ["NC_000013.11:g.28027222A>C", "CM000675.2:g.28027222A>C"],
            "referenceGenome": "GRCh38",
        },
        {
            "chromosome": "13",
            "coordinates": [
                {
                    "allele": "C",
                    "end": 28601359,
                    "referenceAllele": "A",
                    "start": 28601358,
                }
            ],
            "hgvs": ["NC_000013.10:g.28601359A>C", "CM000675.1:g.28601359A>C"],
            "referenceGenome": "GRCh37",
        },
    ],
    "transcriptAlleles": [
        {
            "geneSymbol": "FLT3",
            "geneNCBI_id": 2322,
            "hgvs": ["NM_004119.3:c.2073T>G", "NM_004119.2:c.2073T>G"],
            "genomeAlignments": [
                {
                    "referenceGenome": "GRCh37",
                    "chromosome": "13",
                    "start": 28601358,
                    "end": 28601359,
                }
            ],
            "proteinEffect": {
                "hgvs": "NP_004110.2:p.Phe691Leu",
                "hgvsWellDefined": "NP_004110.2:p.Phe691Leu",
            },
            "MANE": {
                "maneStatus": "MANE Select",
                "nucleotide": {
                    "RefSeq": {
                        "hgvs": "NM_004119.3:c.2073T>G",
                    }
                },
                "protein": {
                    "RefSeq": {
                        "hgvs": "NP_004110.2:p.Phe691Leu",
                    }
                },
            },
        }
    ],
}

VEP_SAMPLE_RECORD = {
    "input": "NC_000013.11:g.28027222A>C",
    "allele_string": "A/C",
    "most_severe_consequence": "missense_variant",
    "transcript_consequences": [
        {
            "transcript_id": "NM_004119.3",
            "hgvsc": "NM_004119.3:c.2073T>G",
            "hgvsp": "NP_004110.2:p.Phe691Leu",
            "mane_select": "ENST00000241453.12",
            "mane": ["MANE_Select"],
            "consequence_terms": ["missense_variant"],
            "protein_start": 691,
            "protein_end": 691,
            "amino_acids": "F/L",
            "cadd_phred": 25.3,
            "cadd_raw": 4.12,
            "fathmm-xf_coding_pred": "D",
            "fathmm-xf_coding_score": 0.88,
            "fathmm-xf_coding_rankscore": 0.91,
            "phylop100way_vertebrate": 7.89,
            "gene_symbol": "FLT3",
        },
        {
            "transcript_id": "NR_130706.2",
            "consequence_terms": ["non_coding_transcript_exon_variant"],
            "cadd_phred": 25.3,
            "cadd_raw": 4.12,
        },
    ],
    "colocated_variants": [
        {
            "frequencies": {
                "C": {
                    "gnomade_nfe": 0.0002,
                    "gnomade": 0.0001,
                    "gnomadg": 0.00015,
                }
            }
        }
    ],
}


client = TestClient(app)


def _component_by_code(body: dict, code: str) -> dict:
    return next(
        component
        for component in body["component"]
        if component["code"]["coding"][0]["code"] == code
    )


def _component_codes(body: dict) -> list[str]:
    return [component["code"]["coding"][0]["code"] for component in body["component"]]


def _single_observation(response) -> dict:
    """GET /predictOncogenicity returns a Bundle holding one Observation."""
    body = response.json()
    assert body["resourceType"] == "Bundle"
    assert body["total"] == 1
    return body["entry"][0]["resource"]


def _write_op2_rules_csv(tmp_path, contents: str):
    path = tmp_path / "op2_rules.csv"
    path.write_text(contents, encoding="utf-8")
    return path


def _write_om1_domains_csv(tmp_path, contents: str):
    path = tmp_path / "om1_clingen_domains_seed.csv"
    path.write_text(contents, encoding="utf-8")
    return path


@pytest.fixture(autouse=True)
def stub_clingen_lookup(monkeypatch: pytest.MonkeyPatch) -> None:
    def fake_fetch_allele_registry_record(submitted_variant: str) -> dict:
        assert submitted_variant
        return CLINGEN_SAMPLE_RECORD

    monkeypatch.setattr(
        variant_normalizer,
        "fetch_allele_registry_record",
        fake_fetch_allele_registry_record,
    )
    monkeypatch.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: VEP_SAMPLE_RECORD,
    )
    monkeypatch.setattr(variant_normalizer, "_pace_ncbi_variation_request", lambda: None)
    monkeypatch.setattr(variant_annotator, "_fetch_dedicated_cadd", lambda query: CaddAnnotation())
    monkeypatch.setattr(hotspots, "_get_hotspot_index", lambda: EMPTY_HOTSPOT_INDEX)
    monkeypatch.setattr(hotspots, "_get_supplement_index", lambda: hotspots.EMPTY_SUPPLEMENT_INDEX)
    monkeypatch.setattr(hotspots, "_get_noncoding_index", lambda: {})
    monkeypatch.setattr(civic_assertions, "load_civic_index", lambda: civic_assertions.EMPTY_CIVIC_INDEX)
    monkeypatch.setattr(predictive, "search_clinvar_variation_ids", lambda query, retmax=100: [])
    monkeypatch.setattr(predictive, "fetch_clinvar_summaries", lambda variation_ids: {})
    functional._GENE_INDEX_CACHE.clear()
    om1._load_om1_domain_rows.cache_clear()
    om1._get_gene_domain_rows.cache_clear()
    op2._load_op2_rules.cache_clear()
    gene_roles.load_gene_roles.cache_clear()


def test_root_exposes_docs() -> None:
    response = client.get("/")

    assert response.status_code == 200
    assert response.json()["docs"] == "/docs"
    assert response.json()["algorithmVersion"] == ALGORITHM_VERSION


def test_health_and_openapi_report_algorithm_version() -> None:
    health = client.get("/health").json()
    assert health["status"] == "ok"
    assert health["algorithmVersion"] == ALGORITHM_VERSION
    assert set(health["dataSnapshots"]) == {
        "cancerHotspots",
        "civicAssertions",
        "clinmave",
        "geneRoles",
        "hotspotSupplement",
        "nonCodingHotspots",
        "om1Domains",
        "op2Rules",
    }
    for snapshot in health["dataSnapshots"].values():
        assert snapshot["snapshotDate"]
    assert client.get("/openapi.json").json()["info"]["version"] == ALGORITHM_VERSION


def test_predict_single_returns_bundle_with_one_observation() -> None:
    response = client.get(
        "/predictOncogenicity",
        params={"variant": "NM_004119.3:c.2073T>G"},
    )

    assert response.status_code == 200
    body = _single_observation(response)
    assert body["resourceType"] == "Observation"
    assert body["status"] == "final"
    assert body["issued"].endswith("Z")
    datetime.fromisoformat(body["issued"].replace("Z", "+00:00"))
    assert body["code"]["coding"][0]["code"] == "oncogenicity-prediction"
    assert body["method"] == {
        "coding": [
            {
                "system": "https://oncogenicity-predictor.example/fhir/CodeSystem/temp-codes",
                "version": ALGORITHM_VERSION,
                "code": "oncogenicity-predictor",
                "display": "OncogenicityPredictor",
            }
        ],
        "text": f"OncogenicityPredictor v{ALGORITHM_VERSION} (https://github.com/rhdolin/oncogenicity-predictor)",
    }
    assert body["valueInteger"] == 2
    assert body["interpretation"][0]["coding"][0]["code"] == "VUS"
    assert body["extension"] == [
        {
            "url": "https://oncogenicity-predictor.example/fhir/StructureDefinition/submitted-variant",
            "valueString": "NM_004119.3:c.2073T>G",
        }
    ]
    assert _component_codes(body) == ["population-evidence", "computational-evidence"]

    population = _component_by_code(body, "population-evidence")
    assert population["valueInteger"] == 1
    assert population["interpretation"] == [
        {
            "coding": [
                {
                    "system": "https://oncogenicity-predictor.example/fhir/CodeSystem/temp-codes",
                    "code": "OP4",
                    "display": "OP4",
                }
            ],
            "text": "Present at low frequency in gnomAD (≤1%; observed 0.02%).",
        }
    ]
    assert "dataAbsentReason" not in population

    computational = _component_by_code(body, "computational-evidence")
    assert computational["valueInteger"] == 1
    assert computational["interpretation"][0]["coding"][0]["code"] == "OP1"
    assert computational["interpretation"][0]["text"] == (
        "CADD supports oncogenicity for this variant (PHRED 25.3; most severe consequence missense_variant)."
    )
    assert "dataAbsentReason" not in computational


TUMOR_TYPE_EXTENSION = {
    "url": "https://oncogenicity-predictor.example/fhir/StructureDefinition/tumor-type",
    "valueString": "Breast Cancer",
}


def test_predict_single_echoes_tumor_type_extension_only_when_supplied() -> None:
    with_tumor = _single_observation(client.get(
        "/predictOncogenicity",
        params={"variant": "NM_004119.3:c.2073T>G", "tumorType": "Breast Cancer"},
    ))
    without_tumor = _single_observation(client.get(
        "/predictOncogenicity",
        params={"variant": "NM_004119.3:c.2073T>G"},
    ))

    assert with_tumor["extension"][1] == TUMOR_TYPE_EXTENSION
    assert len(with_tumor["extension"]) == 2
    assert [ext["url"] for ext in without_tumor["extension"]] == [
        "https://oncogenicity-predictor.example/fhir/StructureDefinition/submitted-variant"
    ]
    assert "tumor-type" not in str(with_tumor["component"])


def test_predict_batch_copies_tumor_type_onto_every_observation() -> None:
    body = client.post(
        "/predictOncogenicity",
        json={"variants": ["NM_004119.3:c.2073T>G", "NM_004119.3:c.2073T>G"], "tumorType": "Breast Cancer"},
    ).json()

    assert body["total"] == 2
    for entry in body["entry"]:
        assert TUMOR_TYPE_EXTENSION in entry["resource"]["extension"]


def test_summarize_evidence_echoes_tumor_type_and_algorithm_version() -> None:
    with_tumor = client.get(
        "/summarizeEvidence",
        params={"variant": "NM_004119.3:c.2073T>G", "tumorType": "Breast Cancer"},
    ).json()
    without_tumor = client.get(
        "/summarizeEvidence",
        params={"variant": "NM_004119.3:c.2073T>G"},
    ).json()

    assert with_tumor["tumorType"] == "Breast Cancer"
    assert with_tumor["algorithmVersion"] == ALGORITHM_VERSION
    assert without_tumor["tumorType"] is None
    assert without_tumor["algorithmVersion"] == ALGORITHM_VERSION
    assert without_tumor["annotationError"] is None


def test_summarize_evidence_records_data_snapshots_per_lane() -> None:
    evidence = client.get("/summarizeEvidence", params={"variant": "NM_004119.3:c.2073T>G"}).json()[
        "oncogenicityEvidence"
    ]
    expected = {
        "hotspots": {"cancerHotspots", "hotspotSupplement", "nonCodingHotspots"},
        "predictive": {"geneRoles", "civicAssertions"},
        "om1": {"om1Domains"},
        "op2": {"op2Rules"},
        "functional": {"clinmave", "geneRoles"},
    }
    for lane, sources in expected.items():
        matched = evidence[lane]["matchedData"]
        assert matched is not None, lane
        assert set(matched["dataSnapshots"]) == sources, lane
    assert "dataSnapshots" not in (evidence["population"]["matchedData"] or {})


def test_annotate_single_returns_annotated_variant() -> None:
    response = client.get(
        "/annotateVariant",
        params={"variant": "NM_004119.3:c.2073T>G"},
    )

    assert response.status_code == 200
    body = response.json()
    assert body["normalizedVariant"]["submitted_variant"] == "NM_004119.3:c.2073T>G"
    assert body["annotationStatus"] == "complete"
    assert body["basicAnnotation"]["mostSevereConsequence"] == "missense_variant"
    transcript_consequence = body["basicAnnotation"]["transcriptConsequences"][0]
    assert transcript_consequence["proteinHgvs"] == "p.F691L"
    assert transcript_consequence["proteinEventType"] == "substitution"
    assert transcript_consequence["rawProteinHgvs"] == "NP_004110.2:p.Phe691Leu"
    assert body["computationalAnnotation"]["fathmmXfCoding"]["prediction"] == "D"


def test_summarize_evidence_returns_raw_summary() -> None:
    response = client.get(
        "/summarizeEvidence",
        params={"variant": "NM_004119.3:c.2073T>G"},
    )

    assert response.status_code == 200
    body = response.json()
    assert body["overallScore"] == 2
    assert "overallClassification" in body
    assert body["overallClassification"] == "VUS"
    assert body["oncogenicityEvidence"]["population"]["evidenceCode"] == "OP4"
    assert body["oncogenicityEvidence"]["population"]["matchedData"]["effectiveAf"] == 0.0002
    assert body["oncogenicityEvidence"]["computational"]["evidenceCode"] == "OP1"
    assert body["oncogenicityEvidence"]["computational"]["matchedData"]["fathmmXfCodingPrediction"] == "D"
    assert body["oncogenicityEvidence"]["hotspots"]["evidenceCode"] is None
    assert body["oncogenicityEvidence"]["hotspots"]["matchedData"]["gene"] == "FLT3"
    assert body["oncogenicityEvidence"]["predictive"]["evidenceCode"] is None
    assert body["oncogenicityEvidence"]["predictive"]["matchedData"]["proteinChangeOneLetter"] == "F691L"
    assert body["oncogenicityEvidence"]["om1"]["status"] == "not_available"
    assert body["oncogenicityEvidence"]["om1"]["dataAbsentReason"] == "unsupported"
    assert body["oncogenicityEvidence"]["op2"]["status"] == "not_available"
    assert body["oncogenicityEvidence"]["op2"]["dataAbsentReason"] == "unsupported"


def test_om1_braf_variant_in_curated_domain_applies(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path,
) -> None:
    domains_path = _write_om1_domains_csv(
        tmp_path,
        "geneSymbol,maneTranscript,maneProtein,domainName,startResidue,"
        "endResidue,excludedResidues,rowStatus,source,sourceVersion,notes\n"
        "BRAF,NM_004333.6,NP_004324.2,CR3 activation segment,594,627,,ready,ClinGen CSPEC,2.3,Curated row\n",
    )
    monkeypatch.setattr(om1, "OM1_DOMAINS_PATH", domains_path)
    om1._load_om1_domain_rows.cache_clear()
    om1._get_gene_domain_rows.cache_clear()

    braf_record = {
        **CLINGEN_SAMPLE_RECORD,
        "transcriptAlleles": [
            {
                "geneSymbol": "BRAF",
                "geneNCBI_id": 673,
                "hgvs": ["NM_004333.6:c.1799T>A"],
                "genomeAlignments": [
                    {
                        "referenceGenome": "GRCh37",
                        "chromosome": "7",
                        "start": 140453135,
                        "end": 140453135,
                    }
                ],
                "proteinEffect": {
                    "hgvs": "NP_004324.2:p.Val600Glu",
                    "hgvsWellDefined": "NP_004324.2:p.Val600Glu",
                },
                "MANE": {
                    "maneStatus": "MANE Select",
                    "nucleotide": {
                        "RefSeq": {
                            "hgvs": "NM_004333.6:c.1799T>A",
                        }
                    },
                    "protein": {
                        "RefSeq": {
                            "hgvs": "NP_004324.2:p.Val600Glu",
                        }
                    },
                },
            }
        ],
    }
    braf_vep_record = {
        **VEP_SAMPLE_RECORD,
        "input": "NC_000007.14:g.140753336T>A",
        "most_severe_consequence": "missense_variant",
        "transcript_consequences": [
            {
                **VEP_SAMPLE_RECORD["transcript_consequences"][0],
                "transcript_id": "NM_004333.6",
                "hgvsc": "NM_004333.6:c.1799T>A",
                "hgvsp": "NP_004324.2:p.Val600Glu",
                "gene_symbol": "BRAF",
                "protein_start": 600,
                "protein_end": 600,
                "amino_acids": "V/E",
                "mane_select": "ENST00000288602.11",
                "mane": ["MANE_Select"],
            }
        ],
        "colocated_variants": [],
    }

    monkeypatch.setattr(
        variant_normalizer,
        "fetch_allele_registry_record",
        lambda submitted_variant: braf_record,
    )
    monkeypatch.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: braf_vep_record,
    )

    response = client.get(
        "/summarizeEvidence",
        params={"variant": "NM_004333.6:c.1799T>A"},
    )

    assert response.status_code == 200
    om1_evidence = response.json()["oncogenicityEvidence"]["om1"]
    assert om1_evidence["status"] == "applied"
    assert om1_evidence["score"] == 2
    assert om1_evidence["evidenceCode"] == "OM1"
    assert om1_evidence["evidenceStatement"] == (
        "Located in a critical and well-established functional domain defined "
        "in the curated local ClinGen domain table."
    )
    assert om1_evidence["matchedData"]["matchedDomain"]["domainName"] == "CR3 activation segment"


def test_om1_braf_variant_outside_curated_domain_does_not_apply(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path,
) -> None:
    domains_path = _write_om1_domains_csv(
        tmp_path,
        "geneSymbol,maneTranscript,maneProtein,domainName,startResidue,"
        "endResidue,excludedResidues,rowStatus,source,sourceVersion,notes\n"
        "BRAF,NM_004333.6,NP_004324.2,CR3 activation segment,594,627,,ready,ClinGen CSPEC,2.3,Curated row\n",
    )
    monkeypatch.setattr(om1, "OM1_DOMAINS_PATH", domains_path)
    om1._load_om1_domain_rows.cache_clear()
    om1._get_gene_domain_rows.cache_clear()

    braf_record = {
        **CLINGEN_SAMPLE_RECORD,
        "transcriptAlleles": [
            {
                "geneSymbol": "BRAF",
                "geneNCBI_id": 673,
                "hgvs": ["NM_004333.6:c.1349T>A"],
                "genomeAlignments": [
                    {
                        "referenceGenome": "GRCh37",
                        "chromosome": "7",
                        "start": 140453585,
                        "end": 140453585,
                    }
                ],
                "proteinEffect": {
                    "hgvs": "NP_004324.2:p.Val450Glu",
                    "hgvsWellDefined": "NP_004324.2:p.Val450Glu",
                },
                "MANE": {
                    "maneStatus": "MANE Select",
                    "nucleotide": {
                        "RefSeq": {
                            "hgvs": "NM_004333.6:c.1349T>A",
                        }
                    },
                    "protein": {
                        "RefSeq": {
                            "hgvs": "NP_004324.2:p.Val450Glu",
                        }
                    },
                },
            }
        ],
    }
    braf_vep_record = {
        **VEP_SAMPLE_RECORD,
        "input": "NC_000007.14:g.140752886T>A",
        "most_severe_consequence": "missense_variant",
        "transcript_consequences": [
            {
                **VEP_SAMPLE_RECORD["transcript_consequences"][0],
                "transcript_id": "NM_004333.6",
                "hgvsc": "NM_004333.6:c.1349T>A",
                "hgvsp": "NP_004324.2:p.Val450Glu",
                "gene_symbol": "BRAF",
                "protein_start": 450,
                "protein_end": 450,
                "amino_acids": "V/E",
                "mane_select": "ENST00000288602.11",
                "mane": ["MANE_Select"],
            }
        ],
        "colocated_variants": [],
    }

    monkeypatch.setattr(
        variant_normalizer,
        "fetch_allele_registry_record",
        lambda submitted_variant: braf_record,
    )
    monkeypatch.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: braf_vep_record,
    )

    response = client.get(
        "/summarizeEvidence",
        params={"variant": "NM_004333.6:c.1349T>A"},
    )

    assert response.status_code == 200
    om1_evidence = response.json()["oncogenicityEvidence"]["om1"]
    assert om1_evidence["status"] == "applied"
    assert om1_evidence["score"] == 0
    assert om1_evidence["evidenceCode"] is None


def test_op2_braf_variant_restricted_match_applies(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path,
) -> None:
    rules_path = _write_op2_rules_csv(
        tmp_path,
        "tumorType,geneSymbol,maneProteinHgvs\n"
        "Hairy Cell Leukemia,BRAF,p.V600E\n",
    )
    monkeypatch.setattr(op2, "OP2_RULES_PATH", rules_path)
    op2._load_op2_rules.cache_clear()

    braf_record = {
        **CLINGEN_SAMPLE_RECORD,
        "transcriptAlleles": [
            {
                "geneSymbol": "BRAF",
                "geneNCBI_id": 673,
                "hgvs": ["NM_004333.6:c.1799T>A"],
                "genomeAlignments": [
                    {
                        "referenceGenome": "GRCh37",
                        "chromosome": "7",
                        "start": 140453135,
                        "end": 140453135,
                    }
                ],
                "proteinEffect": {
                    "hgvs": "NP_004324.2:p.Val600Glu",
                    "hgvsWellDefined": "NP_004324.2:p.Val600Glu",
                },
                "MANE": {
                    "maneStatus": "MANE Select",
                    "nucleotide": {
                        "RefSeq": {
                            "hgvs": "NM_004333.6:c.1799T>A",
                        }
                    },
                    "protein": {
                        "RefSeq": {
                            "hgvs": "NP_004324.2:p.Val600Glu",
                        }
                    },
                },
            }
        ],
    }
    braf_vep_record = {
        **VEP_SAMPLE_RECORD,
        "input": "NC_000007.14:g.140753336T>A",
        "most_severe_consequence": "missense_variant",
        "transcript_consequences": [
            {
                **VEP_SAMPLE_RECORD["transcript_consequences"][0],
                "transcript_id": "NM_004333.6",
                "hgvsc": "NM_004333.6:c.1799T>A",
                "hgvsp": "NP_004324.2:p.Val600Glu",
                "gene_symbol": "BRAF",
                "protein_start": 600,
                "protein_end": 600,
                "amino_acids": "V/E",
                "mane_select": "ENST00000288602.11",
                "mane": ["MANE_Select"],
            }
        ],
        "colocated_variants": [],
    }

    monkeypatch.setattr(
        variant_normalizer,
        "fetch_allele_registry_record",
        lambda submitted_variant: braf_record,
    )
    monkeypatch.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: braf_vep_record,
    )

    response = client.get(
        "/summarizeEvidence",
        params={
            "variant": "NM_004333.6:c.1799T>A",
            "tumorType": "Hairy Cell Leukemia",
        },
    )

    assert response.status_code == 200
    op2_evidence = response.json()["oncogenicityEvidence"]["op2"]
    assert op2_evidence["status"] == "applied"
    assert op2_evidence["score"] == 1
    assert op2_evidence["evidenceCode"] == "OP2"
    assert op2_evidence["evidenceStatement"] == (
        "Somatic variant in a gene associated with a malignancy with a curated single genetic etiology context."
    )
    assert op2_evidence["matchedData"]["maneProteinHgvs"] == "p.V600E"
    assert op2_evidence["matchedData"]["matchedRule"]["tumorType"] == "Hairy Cell Leukemia"


def test_op2_variant_restricted_row_requires_mane_protein_annotation(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path,
) -> None:
    rules_path = _write_op2_rules_csv(
        tmp_path,
        "tumorType,geneSymbol,maneProteinHgvs\n"
        "Hairy Cell Leukemia,BRAF,p.V600E\n",
    )
    monkeypatch.setattr(op2, "OP2_RULES_PATH", rules_path)
    op2._load_op2_rules.cache_clear()

    braf_record = {
        **CLINGEN_SAMPLE_RECORD,
        "transcriptAlleles": [
            {
                "geneSymbol": "BRAF",
                "geneNCBI_id": 673,
                "hgvs": ["NM_004333.6:c.1799T>A"],
                "genomeAlignments": [
                    {
                        "referenceGenome": "GRCh37",
                        "chromosome": "7",
                        "start": 140453135,
                        "end": 140453135,
                    }
                ],
                "proteinEffect": {
                    "hgvs": "NP_004324.2:p.Val600Glu",
                    "hgvsWellDefined": "NP_004324.2:p.Val600Glu",
                },
                "MANE": {
                    "maneStatus": "MANE Select",
                    "nucleotide": {
                        "RefSeq": {
                            "hgvs": "NM_004333.6:c.1799T>A",
                        }
                    },
                    "protein": {
                        "RefSeq": {
                            "hgvs": "NP_004324.2:p.Val600Glu",
                        }
                    },
                },
            }
        ],
    }
    braf_vep_record = {
        **VEP_SAMPLE_RECORD,
        "input": "NC_000007.14:g.140753336T>A",
        "most_severe_consequence": "missense_variant",
        "transcript_consequences": [
            {
                **VEP_SAMPLE_RECORD["transcript_consequences"][0],
                "transcript_id": "NM_004333.6",
                "hgvsc": "NM_004333.6:c.1799T>A",
                "hgvsp": "NP_004324.2:p.Val600Glu",
                "gene_symbol": "BRAF",
                "protein_start": 600,
                "protein_end": 600,
                "amino_acids": "V/E",
                "mane_select": None,
                "mane": None,
            }
        ],
        "colocated_variants": [],
    }

    monkeypatch.setattr(
        variant_normalizer,
        "fetch_allele_registry_record",
        lambda submitted_variant: braf_record,
    )
    monkeypatch.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: braf_vep_record,
    )

    response = client.get(
        "/summarizeEvidence",
        params={
            "variant": "NM_004333.6:c.1799T>A",
            "tumorType": "Hairy Cell Leukemia",
        },
    )

    assert response.status_code == 200
    op2_evidence = response.json()["oncogenicityEvidence"]["op2"]
    assert op2_evidence["status"] == "not_available"
    assert op2_evidence["dataAbsentReason"] == "unsupported"
    assert op2_evidence["matchedData"]["specificRuleProteinHgvs"] == ["p.V600E"]


def test_op2_rb1_broad_row_applies_to_any_rb1_variant(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path,
) -> None:
    rules_path = _write_op2_rules_csv(
        tmp_path,
        "tumorType,geneSymbol,maneProteinHgvs\n"
        "Retinoblastoma,RB1,\n",
    )
    monkeypatch.setattr(op2, "OP2_RULES_PATH", rules_path)
    op2._load_op2_rules.cache_clear()

    rb1_record = {
        **CLINGEN_SAMPLE_RECORD,
        "genomicAlleles": [
            {
                "chromosome": "13",
                "coordinates": [
                    {
                        "allele": "T",
                        "end": 48376639,
                        "referenceAllele": "C",
                        "start": 48376638,
                    }
                ],
                "hgvs": ["NC_000013.11:g.48376639C>T"],
                "referenceGenome": "GRCh38",
            }
        ],
        "transcriptAlleles": [
            {
                "geneSymbol": "RB1",
                "geneNCBI_id": 5925,
                "hgvs": ["NM_000321.3:c.763C>T"],
                "genomeAlignments": [
                    {
                        "referenceGenome": "GRCh37",
                        "chromosome": "13",
                        "start": 48938230,
                        "end": 48938231,
                    }
                ],
                "proteinEffect": {
                    "hgvs": "NP_000312.2:p.Arg255Ter",
                    "hgvsWellDefined": "NP_000312.2:p.Arg255Ter",
                },
                "MANE": {
                    "maneStatus": "MANE Select",
                    "nucleotide": {
                        "RefSeq": {
                            "hgvs": "NM_000321.3:c.763C>T",
                        }
                    },
                    "protein": {
                        "RefSeq": {
                            "hgvs": "NP_000312.2:p.Arg255Ter",
                        }
                    },
                },
            }
        ],
    }
    rb1_vep_record = {
        **VEP_SAMPLE_RECORD,
        "input": "NC_000013.11:g.48376639C>T",
        "most_severe_consequence": "stop_gained",
        "transcript_consequences": [
            {
                **VEP_SAMPLE_RECORD["transcript_consequences"][0],
                "transcript_id": "NM_000321.3",
                "hgvsc": "NM_000321.3:c.763C>T",
                "hgvsp": "NP_000312.2:p.Arg255Ter",
                "gene_symbol": "RB1",
                "protein_start": 255,
                "protein_end": 255,
                "amino_acids": "R/*",
                "mane_select": "ENST00000267163.8",
                "mane": ["MANE_Select"],
                "consequence_terms": ["stop_gained"],
            }
        ],
        "colocated_variants": [],
    }

    monkeypatch.setattr(
        variant_normalizer,
        "fetch_allele_registry_record",
        lambda submitted_variant: rb1_record,
    )
    monkeypatch.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: rb1_vep_record,
    )

    response = client.get(
        "/summarizeEvidence",
        params={
            "variant": "NM_000321.3:c.763C>T",
            "tumorType": "Retinoblastoma",
        },
    )

    assert response.status_code == 200
    op2_evidence = response.json()["oncogenicityEvidence"]["op2"]
    assert op2_evidence["status"] == "applied"
    assert op2_evidence["score"] == 1
    assert op2_evidence["evidenceCode"] == "OP2"
    assert op2_evidence["matchedData"]["matchedRule"]["geneSymbol"] == "RB1"


def test_functional_gene_not_in_retained_panel_is_not_available() -> None:
    response = client.get(
        "/summarizeEvidence",
        params={"variant": "NM_004119.3:c.2073T>G"},
    )

    assert response.status_code == 200
    body = response.json()
    functional_evidence = body["oncogenicityEvidence"]["functional"]
    assert functional_evidence["status"] == "not_available"
    assert functional_evidence["matchedData"]["gene"] == "FLT3"


def test_functional_atm_match_applies_os2(monkeypatch: pytest.MonkeyPatch, tmp_path) -> None:
    clinmave_dir = tmp_path / "clinmave"
    clinmave_dir.mkdir()
    _write_gzip_text(clinmave_dir / "variants.ATM.csv.gz",
        '"Identifier","Chrom","Position","Ref/Alt","Gene name","Score","Dataset ID","Molecular consequence","Functional description","Phenotype","Cross-assay hits","Functional classification","ClinVar information","Population frequency","TCGA summary","MAVE technique","Mutagenesis strategy","Publication"\n'  # noqa: E501
        '"NM_000051.4(ATM):c.283C>T (p.Gln95Ter)","chr11","108229275","C/T","ATM","-0.315","dataset0078","Nonsense","Reduced ATM function in model system","ATM-mediated anti-cell growth with Olaparib","5","Loss-of-function","Pathogenic/Likely pathogenic","6.19792e-07","NA","CRISPR-Based Genome Editing","Base editing","33606978"\n',  # noqa: E501
        encoding="utf-8",
    )

    monkeypatch.setattr(functional, "CLINMAVE_DATA_DIR", clinmave_dir)
    functional._GENE_INDEX_CACHE.clear()

    atm_record = {
        "@id": "http://reg.genome.network/allele/CA164660",
        "genomicAlleles": [
            {
                "chromosome": "11",
                "coordinates": [
                    {
                        "allele": "T",
                        "end": 108229275,
                        "referenceAllele": "C",
                        "start": 108229274,
                    }
                ],
                "hgvs": ["NC_000011.10:g.108229275C>T"],
                "referenceGenome": "GRCh38",
            }
        ],
        "transcriptAlleles": [
            {
                "geneSymbol": "ATM",
                "geneNCBI_id": 472,
                "hgvs": ["NM_000051.4:c.283C>T"],
                "genomeAlignments": [
                    {
                        "referenceGenome": "GRCh37",
                        "chromosome": "11",
                        "start": 108100001,
                        "end": 108100002,
                    }
                ],
                "proteinEffect": {
                    "hgvs": "NP_000042.3:p.Gln95Ter",
                    "hgvsWellDefined": "NP_000042.3:p.Gln95Ter",
                },
                "MANE": {
                    "maneStatus": "MANE Select",
                    "nucleotide": {
                        "RefSeq": {
                            "hgvs": "NM_000051.4:c.283C>T",
                        }
                    },
                    "protein": {
                        "RefSeq": {
                            "hgvs": "NP_000042.3:p.Gln95Ter",
                        }
                    },
                },
            }
        ],
    }

    atm_vep_record = {
        **VEP_SAMPLE_RECORD,
        "input": "NC_000011.10:g.108229275C>T",
        "most_severe_consequence": "stop_gained",
        "transcript_consequences": [
            {
                "transcript_id": "NM_000051.4",
                "hgvsc": "NM_000051.4:c.283C>T",
                "hgvsp": "NP_000042.3:p.Gln95Ter",
                "mane_select": "ENST00000278616.10",
                "mane": ["MANE_Select"],
                "consequence_terms": ["stop_gained"],
                "protein_start": 95,
                "protein_end": 95,
                "amino_acids": "Q/*",
                "cadd_phred": 36.0,
                "cadd_raw": 7.62,
                "fathmm-xf_coding_pred": "N",
                "fathmm-xf_coding_score": 0.09,
                "fathmm-xf_coding_rankscore": 0.18,
                "phylop100way_vertebrate": 5.8,
                "gene_symbol": "ATM",
            }
        ],
        "colocated_variants": [],
    }

    monkeypatch.setattr(
        variant_normalizer,
        "fetch_allele_registry_record",
        lambda submitted_variant: atm_record,
    )
    monkeypatch.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: atm_vep_record,
    )

    response = client.get(
        "/summarizeEvidence",
        params={"variant": "NM_000051.4:c.283C>T"},
    )

    assert response.status_code == 200
    body = response.json()
    functional_evidence = body["oncogenicityEvidence"]["functional"]
    assert functional_evidence["status"] == "applied"
    assert functional_evidence["score"] == 4
    assert functional_evidence["evidenceCode"] == "OS2"
    assert functional_evidence["evidenceStatement"] == (
        "ClinMAVE shows loss-of-function for this variant in tumor suppressor gene ATM."
    )
    assert functional_evidence["matchedData"]["maneSelectB38"] == "NM_000051.4:c.283C>T"


def test_functional_atm_normal_match_applies_sbs2(
    monkeypatch: pytest.MonkeyPatch, tmp_path
) -> None:
    clinmave_dir = tmp_path / "clinmave"
    clinmave_dir.mkdir()
    _write_gzip_text(clinmave_dir / "variants.ATM.csv.gz",
        '"Identifier","Chrom","Position","Ref/Alt","Gene name","Score","Dataset ID","Molecular consequence","Functional description","Phenotype","Cross-assay hits","Functional classification","ClinVar information","Population frequency","TCGA summary","MAVE technique","Mutagenesis strategy","Publication"\n'  # noqa: E501
        '"NM_000051.4(ATM):c.283C>T (p.Gln95Ter)","chr11","108229275","C/T","ATM","-0.315","dataset0078","Nonsense","Neutral ATM function in model system","ATM-mediated anti-cell growth with Olaparib","5","Functionally normal","Pathogenic/Likely pathogenic","6.19792e-07","NA","CRISPR-Based Genome Editing","Base editing","33606978"\n',  # noqa: E501
        encoding="utf-8",
    )

    monkeypatch.setattr(functional, "CLINMAVE_DATA_DIR", clinmave_dir)
    functional._GENE_INDEX_CACHE.clear()

    atm_record = {
        "@id": "http://reg.genome.network/allele/CA164660",
        "genomicAlleles": [
            {
                "chromosome": "11",
                "coordinates": [
                    {
                        "allele": "T",
                        "end": 108229275,
                        "referenceAllele": "C",
                        "start": 108229274,
                    }
                ],
                "hgvs": ["NC_000011.10:g.108229275C>T"],
                "referenceGenome": "GRCh38",
            }
        ],
        "transcriptAlleles": [
            {
                "geneSymbol": "ATM",
                "geneNCBI_id": 472,
                "hgvs": ["NM_000051.4:c.283C>T"],
                "genomeAlignments": [
                    {
                        "referenceGenome": "GRCh37",
                        "chromosome": "11",
                        "start": 108100001,
                        "end": 108100002,
                    }
                ],
                "proteinEffect": {
                    "hgvs": "NP_000042.3:p.Gln95Ter",
                    "hgvsWellDefined": "NP_000042.3:p.Gln95Ter",
                },
                "MANE": {
                    "maneStatus": "MANE Select",
                    "nucleotide": {
                        "RefSeq": {
                            "hgvs": "NM_000051.4:c.283C>T",
                        }
                    },
                    "protein": {
                        "RefSeq": {
                            "hgvs": "NP_000042.3:p.Gln95Ter",
                        }
                    },
                },
            }
        ],
    }

    atm_vep_record = {
        **VEP_SAMPLE_RECORD,
        "input": "NC_000011.10:g.108229275C>T",
        "most_severe_consequence": "stop_gained",
        "transcript_consequences": [
            {
                "transcript_id": "NM_000051.4",
                "hgvsc": "NM_000051.4:c.283C>T",
                "hgvsp": "NP_000042.3:p.Gln95Ter",
                "mane_select": "ENST00000278616.10",
                "mane": ["MANE_Select"],
                "consequence_terms": ["stop_gained"],
                "protein_start": 95,
                "protein_end": 95,
                "amino_acids": "Q/*",
                "cadd_phred": 36.0,
                "cadd_raw": 7.62,
                "fathmm-xf_coding_pred": "N",
                "fathmm-xf_coding_score": 0.09,
                "fathmm-xf_coding_rankscore": 0.18,
                "phylop100way_vertebrate": 5.8,
                "gene_symbol": "ATM",
            }
        ],
        "colocated_variants": [],
    }

    monkeypatch.setattr(
        variant_normalizer,
        "fetch_allele_registry_record",
        lambda submitted_variant: atm_record,
    )
    monkeypatch.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: atm_vep_record,
    )

    response = client.get(
        "/summarizeEvidence",
        params={"variant": "NM_000051.4:c.283C>T"},
    )

    assert response.status_code == 200
    body = response.json()
    functional_evidence = body["oncogenicityEvidence"]["functional"]
    assert functional_evidence["status"] == "applied"
    assert functional_evidence["score"] == -4
    assert functional_evidence["evidenceCode"] == "SBS2"


CLINMAVE_HEADER = (
    '"Identifier","Chrom","Position","Ref/Alt","Gene name","Score","Dataset ID","Molecular consequence",'
    '"Functional description","Phenotype","Cross-assay hits","Functional classification","ClinVar information",'
    '"Population frequency","TCGA summary","MAVE technique","Mutagenesis strategy","Publication"\n'
)


def _clinmave_row(identifier: str, classification: str, dataset: str = "dataset0001") -> str:
    return (
        f'"{identifier}","chr13","28027222","A/T","FLT3","1.0","{dataset}","Missense","desc","pheno","1",'
        f'"{classification}","","","NA","Deep Mutational Scanning","Saturation mutagenesis","12345678"\n'
    )


def _functional_with_clinmave_rows(monkeypatch: pytest.MonkeyPatch, tmp_path, rows: list[str], vep_record=None) -> dict:
    clinmave_dir = tmp_path / "clinmave"
    clinmave_dir.mkdir()
    _write_gzip_text(clinmave_dir / "variants.FLT3.csv.gz", CLINMAVE_HEADER + "".join(rows))
    monkeypatch.setattr(functional, "CLINMAVE_DATA_DIR", clinmave_dir)
    functional._GENE_INDEX_CACHE.clear()
    if vep_record is not None:
        monkeypatch.setattr(variant_annotator, "fetch_vep_annotation_record", lambda normalized_variant: vep_record)
    body = client.get("/summarizeEvidence", params={"variant": "NM_004119.3:c.2073T>G"}).json()
    return body["oncogenicityEvidence"]["functional"]


def test_functional_protein_fallback_matches_same_missense_change(monkeypatch: pytest.MonkeyPatch, tmp_path) -> None:
    functional_evidence = _functional_with_clinmave_rows(
        monkeypatch,
        tmp_path,
        [
            _clinmave_row("NM_004119.2(FLT3):c.2073T>A (p.Phe691Leu)", "Gain-of-function"),
            _clinmave_row("NM_004119.3(FLT3):c.2071T>C (p.Phe691Ser)", "Loss-of-function"),
        ],
    )
    assert functional_evidence["evidenceCode"] == "OS2"
    assert functional_evidence["matchedData"]["matchType"] == "protein"
    assert functional_evidence["matchedData"]["matchingClinmaveIdentifiers"] == [
        "NM_004119.2(FLT3):c.2073T>A (p.Phe691Leu)"
    ]
    assert functional_evidence["matchedData"]["maneSelectB38"] == "NM_004119.3:c.2073T>G"
    assert functional_evidence["matchedData"]["clinmaveTranscriptHgvs"] == "NM_004119.2:c.2073T>A"


def test_functional_exact_match_takes_precedence_over_protein_match(monkeypatch: pytest.MonkeyPatch, tmp_path) -> None:
    functional_evidence = _functional_with_clinmave_rows(
        monkeypatch,
        tmp_path,
        [
            _clinmave_row("NM_004119.3(FLT3):c.2073T>G (p.Phe691Leu)", "Functionally normal"),
            _clinmave_row("NM_004119.3(FLT3):c.2073T>A (p.Phe691Leu)", "Gain-of-function"),
        ],
    )
    assert functional_evidence["evidenceCode"] == "SBS2"
    assert functional_evidence["matchedData"]["matchType"] == "exact"
    assert functional_evidence["matchedData"]["matchingRowCount"] == 1


def test_functional_protein_fallback_conflicting_rows_score_zero(monkeypatch: pytest.MonkeyPatch, tmp_path) -> None:
    functional_evidence = _functional_with_clinmave_rows(
        monkeypatch,
        tmp_path,
        [
            _clinmave_row("NM_004119.3(FLT3):c.2073T>A (p.Phe691Leu)", "Gain-of-function", "dataset0001"),
            _clinmave_row("NM_004119.3(FLT3):c.2071_2073delinsCTA (p.Phe691Leu)", "Functionally normal", "dataset0002"),
        ],
    )
    assert functional_evidence["status"] == "applied"
    assert functional_evidence["score"] == 0
    assert functional_evidence["matchedData"]["matchType"] == "protein"
    assert "protein change p.Phe691Leu" in functional_evidence["evidenceStatement"]


def test_functional_protein_fallback_requires_same_transcript_and_missense(
    monkeypatch: pytest.MonkeyPatch, tmp_path
) -> None:
    other_transcript = _functional_with_clinmave_rows(
        monkeypatch,
        tmp_path,
        [_clinmave_row("NM_999999.1(FLT3):c.2073T>A (p.Phe691Leu)", "Gain-of-function")],
    )
    assert other_transcript["status"] == "not_available"
    assert other_transcript["matchedData"]["proteinChangeChecked"] == "p.Phe691Leu"

    synonymous_record = {**VEP_SAMPLE_RECORD, "most_severe_consequence": "synonymous_variant"}
    (tmp_path / "clinmave").rename(tmp_path / "clinmave_old")
    synonymous = _functional_with_clinmave_rows(
        monkeypatch,
        tmp_path,
        [_clinmave_row("NM_004119.3(FLT3):c.2073T>A (p.Phe691Leu)", "Gain-of-function")],
        vep_record=synonymous_record,
    )
    assert synonymous["status"] == "not_available"
    assert synonymous["matchedData"]["proteinChangeChecked"] is None


def test_functional_gata3_requires_tumor_type(monkeypatch: pytest.MonkeyPatch, tmp_path) -> None:
    clinmave_dir = tmp_path / "clinmave"
    clinmave_dir.mkdir()
    _write_gzip_text(clinmave_dir / "variants.GATA3.csv.gz",
        '"Identifier","Chrom","Position","Ref/Alt","Gene name","Score","Dataset ID","Molecular consequence","Functional description","Phenotype","Cross-assay hits","Functional classification","ClinVar information","Population frequency","TCGA summary","MAVE technique","Mutagenesis strategy","Publication"\n'  # noqa: E501
        '"NM_001002295.2(GATA3):c.1A>G (p.Met1Val)","chr10","8045419","A/G","GATA3","1.0","dataset0001","Missense","Activating effect in model system","example phenotype","1","Gain-of-function","","","NA","Deep Mutational Scanning","Saturation mutagenesis","12345678"\n',  # noqa: E501
        encoding="utf-8",
    )

    monkeypatch.setattr(functional, "CLINMAVE_DATA_DIR", clinmave_dir)
    functional._GENE_INDEX_CACHE.clear()

    gata3_record = {
        "@id": "http://reg.genome.network/allele/CATEST",
        "genomicAlleles": [
            {
                "chromosome": "10",
                "coordinates": [
                    {
                        "allele": "G",
                        "end": 8045419,
                        "referenceAllele": "A",
                        "start": 8045418,
                    }
                ],
                "hgvs": ["NC_000010.11:g.8045419A>G"],
                "referenceGenome": "GRCh38",
            }
        ],
        "transcriptAlleles": [
            {
                "geneSymbol": "GATA3",
                "geneNCBI_id": 2625,
                "hgvs": ["NM_001002295.2:c.1A>G"],
                "genomeAlignments": [
                    {
                        "referenceGenome": "GRCh37",
                        "chromosome": "10",
                        "start": 8116649,
                        "end": 8116650,
                    }
                ],
                "proteinEffect": {
                    "hgvs": "NP_001002295.1:p.Met1Val",
                    "hgvsWellDefined": "NP_001002295.1:p.Met1Val",
                },
                "MANE": {
                    "maneStatus": "MANE Select",
                    "nucleotide": {
                        "RefSeq": {
                            "hgvs": "NM_001002295.2:c.1A>G",
                        }
                    },
                    "protein": {
                        "RefSeq": {
                            "hgvs": "NP_001002295.1:p.Met1Val",
                        }
                    },
                },
            }
        ],
    }

    gata3_vep_record = {
        **VEP_SAMPLE_RECORD,
        "input": "NC_000010.11:g.8045419A>G",
        "most_severe_consequence": "missense_variant",
        "transcript_consequences": [
            {
                "transcript_id": "NM_001002295.2",
                "hgvsc": "NM_001002295.2:c.1A>G",
                "hgvsp": "NP_001002295.1:p.Met1Val",
                "mane_select": "ENST00000379328.9",
                "mane": ["MANE_Select"],
                "consequence_terms": ["missense_variant"],
                "protein_start": 1,
                "protein_end": 1,
                "amino_acids": "M/V",
                "cadd_phred": 22.0,
                "cadd_raw": 4.1,
                "fathmm-xf_coding_pred": "D",
                "fathmm-xf_coding_score": 0.8,
                "fathmm-xf_coding_rankscore": 0.7,
                "phylop100way_vertebrate": 4.0,
                "gene_symbol": "GATA3",
            }
        ],
        "colocated_variants": [],
    }

    monkeypatch.setattr(
        variant_normalizer,
        "fetch_allele_registry_record",
        lambda submitted_variant: gata3_record,
    )
    monkeypatch.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: gata3_vep_record,
    )

    response_without_tumor = client.get(
        "/summarizeEvidence",
        params={"variant": "NM_001002295.2:c.1A>G"},
    )
    response_with_tumor = client.get(
        "/summarizeEvidence",
        params={
            "variant": "NM_001002295.2:c.1A>G",
            "tumorType": "Hodgkin Lymphoma",
        },
    )

    assert response_without_tumor.status_code == 200
    functional_without_tumor = response_without_tumor.json()["oncogenicityEvidence"]["functional"]
    assert functional_without_tumor["status"] == "not_available"

    assert response_with_tumor.status_code == 200
    functional_with_tumor = response_with_tumor.json()["oncogenicityEvidence"]["functional"]
    assert functional_with_tumor["status"] == "applied"
    assert functional_with_tumor["evidenceCode"] == "OS2"


def test_gene_roles_come_from_oncokb_cancer_gene_list() -> None:
    # Gene Type in data/OncoKB_CancerGeneList.tsv
    assert gene_roles.classify_base_gene_role("XRCC2") == gene_roles.GENE_ROLE_TSG  # no role in the v1 dictionary
    assert gene_roles.classify_base_gene_role("KRAS") == gene_roles.GENE_ROLE_ONCOGENE
    assert gene_roles.classify_base_gene_role("GATA3") == gene_roles.GENE_ROLE_BOTH
    assert gene_roles.classify_base_gene_role("ACTB") == gene_roles.GENE_ROLE_NEITHER  # INSUFFICIENT_EVIDENCE
    assert gene_roles.classify_base_gene_role("NOT_A_GENE") == gene_roles.GENE_ROLE_NEITHER
    assert gene_roles.resolve_gene_role("GATA3", "Hodgkin Lymphoma") == gene_roles.GENE_ROLE_ONCOGENE
    assert gene_roles.resolve_gene_role("GATA3", None) is None


def test_predictive_gata3_uses_tumor_type_for_ovs1(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    gata3_record = {
        "@id": "http://reg.genome.network/allele/CATEST3",
        "genomicAlleles": [
            {
                "chromosome": "10",
                "coordinates": [
                    {
                        "allele": "A",
                        "end": 8055658,
                        "referenceAllele": "G",
                        "start": 8055657,
                    }
                ],
                "hgvs": ["NC_000010.11:g.8055658G>A"],
                "referenceGenome": "GRCh38",
            }
        ],
        "transcriptAlleles": [
            {
                "geneSymbol": "GATA3",
                "geneNCBI_id": 2625,
                "hgvs": ["NM_001002295.2:c.3G>A"],
                "genomeAlignments": [
                    {
                        "referenceGenome": "GRCh37",
                        "chromosome": "10",
                        "start": 8116731,
                        "end": 8116732,
                    }
                ],
                "proteinEffect": {
                    "hgvs": "NP_001002295.1:p.Met1Ile",
                    "hgvsWellDefined": "NP_001002295.1:p.Met1Ile",
                },
                "MANE": {
                    "maneStatus": "MANE Select",
                    "nucleotide": {
                        "RefSeq": {
                            "hgvs": "NM_001002295.2:c.3G>A",
                        }
                    },
                    "protein": {
                        "RefSeq": {
                            "hgvs": "NP_001002295.1:p.Met1Ile",
                        }
                    },
                },
            }
        ],
    }

    gata3_vep_record = {
        **VEP_SAMPLE_RECORD,
        "input": "NC_000010.11:g.8055658G>A",
        "most_severe_consequence": "start_lost",
        "transcript_consequences": [
            {
                "transcript_id": "NM_001002295.2",
                "hgvsc": "NM_001002295.2:c.3G>A",
                "hgvsp": "NP_001002295.1:p.Met1Ile",
                "mane_select": "ENST00000379328.9",
                "mane": ["MANE_Select"],
                "consequence_terms": ["start_lost"],
                "protein_start": 1,
                "protein_end": 1,
                "amino_acids": "M/I",
                "cadd_phred": 27.8,
                "cadd_raw": 4.97372,
                "fathmm-xf_coding_pred": "N",
                "fathmm-xf_coding_score": 0.099101,
                "fathmm-xf_coding_rankscore": 0.19857,
                "phylop100way_vertebrate": 9.496,
                "gene_symbol": "GATA3",
            }
        ],
        "colocated_variants": [],
    }

    monkeypatch.setattr(
        variant_normalizer,
        "fetch_allele_registry_record",
        lambda submitted_variant: gata3_record,
    )
    monkeypatch.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: gata3_vep_record,
    )

    response_without_tumor = client.get(
        "/summarizeEvidence",
        params={"variant": "NM_001002295.2:c.3G>A"},
    )
    response_tsg = client.get(
        "/summarizeEvidence",
        params={
            "variant": "NM_001002295.2:c.3G>A",
            "tumorType": "Breast Cancer",
        },
    )
    response_oncogene = client.get(
        "/summarizeEvidence",
        params={
            "variant": "NM_001002295.2:c.3G>A",
            "tumorType": "Hodgkin Lymphoma",
        },
    )

    predictive_without_tumor = response_without_tumor.json()["oncogenicityEvidence"][
        "predictive"
    ]
    # Dual-role policy: without a tumor type, a null variant counts toward OVS1.
    assert predictive_without_tumor["status"] == "applied"
    assert predictive_without_tumor["evidenceCode"] == "OVS1"
    assert predictive_without_tumor["score"] == 8
    assert predictive_without_tumor["evidenceStatement"] == (
        "start_lost variant in GATA3, a gene with both oncogene and tumor suppressor roles; "
        "loss of function acts through its tumor suppressor role."
    )
    assert predictive_without_tumor["matchedData"]["ovs1RoleBasis"] == "dual_role_policy"

    predictive_tsg = response_tsg.json()["oncogenicityEvidence"]["predictive"]
    assert predictive_tsg["status"] == "applied"
    assert predictive_tsg["score"] == 8
    assert predictive_tsg["evidenceCode"] == "OVS1"
    assert predictive_tsg["evidenceStatement"] == "start_lost variant in known tumor suppressor gene GATA3."
    assert predictive_tsg["matchedData"]["resolvedGeneRole"] == "tsg"

    predictive_oncogene = response_oncogene.json()["oncogenicityEvidence"]["predictive"]
    assert predictive_oncogene["status"] == "applied"
    assert predictive_oncogene["score"] == 0
    assert predictive_oncogene["evidenceCode"] is None
    assert predictive_oncogene["matchedData"]["resolvedGeneRole"] == "oncogene"
    assert predictive_oncogene["evidenceStatement"] == (
        "Predictive evidence did not meet current scoring criteria."
    )


def test_functional_conflicting_clinmave_rows_return_applied_zero(
    monkeypatch: pytest.MonkeyPatch, tmp_path
) -> None:
    clinmave_dir = tmp_path / "clinmave"
    clinmave_dir.mkdir()
    _write_gzip_text(clinmave_dir / "variants.ATM.csv.gz",
        '"Identifier","Chrom","Position","Ref/Alt","Gene name","Score","Dataset ID","Molecular consequence","Functional description","Phenotype","Cross-assay hits","Functional classification","ClinVar information","Population frequency","TCGA summary","MAVE technique","Mutagenesis strategy","Publication"\n'  # noqa: E501
        '"NM_000051.4(ATM):c.797G>A (p.Trp266Ter)","chr11","108244922","G/A","ATM","-1.0","dataset0001","Nonsense","Reduced ATM activity","ATM phenotype","5","Loss-of-function","","","NA","CRISPR-Based Genome Editing","Base editing","12345678"\n'  # noqa: E501
        '"NM_000051.4(ATM):c.797G>A (p.Trp266Ter)","chr11","108244922","G/A","ATM","0.5","dataset0002","Nonsense","Neutral ATM activity","ATM phenotype","5","Functionally normal","","","NA","CRISPR-Based Genome Editing","Base editing","12345678"\n',  # noqa: E501
        encoding="utf-8",
    )

    monkeypatch.setattr(functional, "CLINMAVE_DATA_DIR", clinmave_dir)
    functional._GENE_INDEX_CACHE.clear()

    atm_record = {
        "@id": "http://reg.genome.network/allele/CATEST2",
        "genomicAlleles": [
            {
                "chromosome": "11",
                "coordinates": [
                    {
                        "allele": "A",
                        "end": 108244922,
                        "referenceAllele": "G",
                        "start": 108244921,
                    }
                ],
                "hgvs": ["NC_000011.10:g.108244922G>A"],
                "referenceGenome": "GRCh38",
            }
        ],
        "transcriptAlleles": [
            {
                "geneSymbol": "ATM",
                "geneNCBI_id": 472,
                "hgvs": ["NM_000051.4:c.797G>A"],
                "genomeAlignments": [
                    {
                        "referenceGenome": "GRCh37",
                        "chromosome": "11",
                        "start": 108111262,
                        "end": 108111263,
                    }
                ],
                "proteinEffect": {
                    "hgvs": "NP_000042.3:p.Trp266Ter",
                    "hgvsWellDefined": "NP_000042.3:p.Trp266Ter",
                },
                "MANE": {
                    "maneStatus": "MANE Select",
                    "nucleotide": {
                        "RefSeq": {
                            "hgvs": "NM_000051.4:c.797G>A",
                        }
                    },
                    "protein": {
                        "RefSeq": {
                            "hgvs": "NP_000042.3:p.Trp266Ter",
                        }
                    },
                },
            }
        ],
    }

    atm_vep_record = {
        **VEP_SAMPLE_RECORD,
        "input": "NC_000011.10:g.108244922G>A",
        "most_severe_consequence": "stop_gained",
        "transcript_consequences": [
            {
                "transcript_id": "NM_000051.4",
                "hgvsc": "NM_000051.4:c.797G>A",
                "hgvsp": "NP_000042.3:p.Trp266Ter",
                "mane_select": "ENST00000278616.10",
                "mane": ["MANE_Select"],
                "consequence_terms": ["stop_gained"],
                "protein_start": 266,
                "protein_end": 266,
                "amino_acids": "W/*",
                "cadd_phred": 36.0,
                "cadd_raw": 7.0,
                "fathmm-xf_coding_pred": "D",
                "fathmm-xf_coding_score": 0.9,
                "fathmm-xf_coding_rankscore": 0.9,
                "phylop100way_vertebrate": 5.0,
                "gene_symbol": "ATM",
            }
        ],
        "colocated_variants": [],
    }

    monkeypatch.setattr(
        variant_normalizer,
        "fetch_allele_registry_record",
        lambda submitted_variant: atm_record,
    )
    monkeypatch.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: atm_vep_record,
    )

    response = client.get(
        "/summarizeEvidence",
        params={"variant": "NM_000051.4:c.797G>A"},
    )

    assert response.status_code == 200
    functional_evidence = response.json()["oncogenicityEvidence"]["functional"]
    assert functional_evidence["status"] == "applied"
    assert functional_evidence["score"] == 0
    assert "conflicting functional classifications" in functional_evidence["evidenceStatement"]
    assert functional_evidence["dataAbsentReason"] is None
    assert functional_evidence["matchedData"]["matchingRowCount"] == 2


def test_predict_batch_returns_bundle() -> None:
    response = client.post(
        "/predictOncogenicity",
        json={"variants": ["NM_004119.3:c.2073T>G", "NC_000013.11:g.28027222A>C"]},
    )

    assert response.status_code == 200
    body = response.json()
    assert body["resourceType"] == "Bundle"
    assert body["type"] == "collection"
    assert body["total"] == 2
    assert len(body["entry"]) == 2
    assert body["entry"][0]["resource"]["resourceType"] == "Observation"
    assert body["entry"][0]["resource"]["valueInteger"] == 2
    assert body["entry"][1]["resource"]["valueInteger"] == 2


def _stub_ncbi_spdi_translation(
    monkeypatch: pytest.MonkeyPatch,
    status_code: int,
    payload: dict,
) -> list[str]:
    requested_urls: list[str] = []

    def fake_get(url: str, timeout: float) -> httpx.Response:
        requested_urls.append(url)
        return httpx.Response(status_code, request=httpx.Request("GET", url), json=payload)

    monkeypatch.setattr(variant_normalizer.httpx, "get", fake_get)
    return requested_urls


def test_spdi_variant_is_translated_to_hgvs_before_clingen(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    requested_urls = _stub_ncbi_spdi_translation(
        monkeypatch,
        200,
        {"data": {"hgvs": "NC_000013.11:g.28027222A>C"}},
    )
    clingen_queries: list[str] = []

    def fake_fetch_allele_registry_record(queried_variant: str) -> dict:
        clingen_queries.append(queried_variant)
        return CLINGEN_SAMPLE_RECORD

    monkeypatch.setattr(
        variant_normalizer,
        "fetch_allele_registry_record",
        fake_fetch_allele_registry_record,
    )

    response = client.get(
        "/annotateVariant",
        params={"variant": "NC_000013.11:28027221:A:C"},
    )

    assert response.status_code == 200
    assert requested_urls == [
        "https://api.ncbi.nlm.nih.gov/variation/v0/spdi/NC_000013.11:28027221:A:C/hgvs"
    ]
    assert clingen_queries == ["NC_000013.11:g.28027222A>C"]
    normalized_variant = response.json()["normalizedVariant"]
    assert normalized_variant["submitted_variant"] == "NC_000013.11:28027221:A:C"
    assert normalized_variant["normalization"]["queried_variant"] == "NC_000013.11:g.28027222A>C"


def test_predict_single_keeps_submitted_spdi_in_fhir_extension(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    _stub_ncbi_spdi_translation(
        monkeypatch,
        200,
        {"data": {"hgvs": "NM_004119.3:c.2073T>G"}},
    )

    response = client.get(
        "/predictOncogenicity",
        params={"variant": "NM_004119.3:2138:T:G"},
    )

    assert response.status_code == 200
    assert _single_observation(response)["extension"] == [
        {
            "url": "https://oncogenicity-predictor.example/fhir/StructureDefinition/submitted-variant",
            "valueString": "NM_004119.3:2138:T:G",
        }
    ]


def test_spdi_translation_error_returns_400_with_ncbi_message(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    _stub_ncbi_spdi_translation(
        monkeypatch,
        422,
        {
            "error": {
                "code": 422,
                "message": "The reference sequence for 'NC_000013.11' at position '28027221' ('A'), "
                "is not equal to variant's asserted reference ('G')",
            }
        },
    )

    response = client.get(
        "/predictOncogenicity",
        params={"variant": "NC_000013.11:28027221:G:C"},
    )

    assert response.status_code == 400
    detail = response.json()["detail"]
    assert detail.startswith("NCBI SPDI to HGVS translation failed for 'NC_000013.11:28027221:G:C'.")
    assert "is not equal to variant's asserted reference ('G')" in detail


@pytest.mark.parametrize(
    "variant",
    [
        "NP_004110.2:p.Phe691Leu",
        "ENST00000241453.12:c.2073T>G",
        "NG_007066.1:g.5000A>C",
        "NP_004110.2:690:F:L",
    ],
)
def test_unsupported_reference_sequence_returns_400(variant: str) -> None:
    response = client.get("/predictOncogenicity", params={"variant": variant})

    assert response.status_code == 400
    assert response.json()["detail"] == (
        f"Unsupported reference sequence in '{variant}'. "
        "Variants must use an NCBI chromosome (NC_) or transcript (NM_) reference sequence."
    )


def test_ncbi_variation_requests_are_paced_to_one_per_second(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    clock = {"now": 100.0}
    sleeps: list[float] = []

    def fake_sleep(seconds: float) -> None:
        sleeps.append(seconds)
        clock["now"] += seconds

    monkeypatch.setattr(variant_normalizer.time, "monotonic", lambda: clock["now"])
    monkeypatch.setattr(variant_normalizer.time, "sleep", fake_sleep)
    monkeypatch.setattr(variant_normalizer, "_last_ncbi_variation_request_started_at", 0.0)

    REAL_PACE_NCBI_VARIATION_REQUEST()
    clock["now"] += 0.25
    REAL_PACE_NCBI_VARIATION_REQUEST()

    assert sleeps == [pytest.approx(0.75)]


def test_predictive_os1_matches_exact_protein_alias(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(
        predictive,
        "search_clinvar_variation_ids",
        lambda query, retmax=100: ["40364", "13964"],
    )
    monkeypatch.setattr(
        predictive,
        "fetch_clinvar_summaries",
        lambda variation_ids: {
            "40364": {
                "protein_change": "G464V, G427V, G376V, G442V, G412V, G430V, G467V, G504V",
                "oncogenicity_classification": {"description": "Oncogenic"},
                "title": "NM_004333.6(BRAF):c.1391G>T (p.Gly464Val)",
            },
            "13964": {
                "protein_change": "G464E, G427E, G442E, G504E, G412E, G467E, G376E, G430E",
                "oncogenicity_classification": {"description": "Oncogenic"},
                "title": "NM_004333.6(BRAF):c.1391G>A (p.Gly464Glu)",
            },
        },
    )

    braf_record = {
        **CLINGEN_SAMPLE_RECORD,
        "transcriptAlleles": [
            {
                "geneSymbol": "BRAF",
                "geneNCBI_id": 673,
                "hgvs": ["NM_004333.6:c.1391G>T"],
                "genomeAlignments": [
                    {
                        "referenceGenome": "GRCh37",
                        "chromosome": "7",
                        "start": 140453135,
                        "end": 140453135,
                    }
                ],
                "proteinEffect": {
                    "hgvs": "NP_004324.2:p.Gly464Val",
                    "hgvsWellDefined": "NP_004324.2:p.Gly464Val",
                },
                "MANE": {
                    "maneStatus": "MANE Select",
                    "nucleotide": {
                        "RefSeq": {
                            "hgvs": "NM_004333.6:c.1391G>T",
                        }
                    },
                    "protein": {
                        "RefSeq": {
                            "hgvs": "NP_004324.2:p.Gly464Val",
                        }
                    },
                },
            }
        ],
    }

    original_fetch = variant_normalizer.fetch_allele_registry_record
    try:
        variant_normalizer.fetch_allele_registry_record = lambda submitted_variant: braf_record
        response = client.get(
            "/summarizeEvidence",
            params={"variant": "NC_000007.14:g.140781617C>A"},
        )
    finally:
        variant_normalizer.fetch_allele_registry_record = original_fetch

    assert response.status_code == 200
    body = response.json()
    predictive_evidence = body["oncogenicityEvidence"]["predictive"]
    assert predictive_evidence["score"] == 4
    assert predictive_evidence["evidenceCode"] == "OS1"
    assert predictive_evidence["evidenceStatement"] == (
        "Same amino acid change as a previously established somatic oncogenic ClinVar variant."
    )
    assert predictive_evidence["matchedData"]["matchedVariationId"] == "40364"
    assert predictive_evidence["matchedData"]["proteinChangeOneLetter"] == "G464V"


def _civic_assertion(variant: str, aid: str = "AID900", status: str = "SUBMITTED", caid: str = "") -> "civic_assertions.CivicAssertion":
    return civic_assertions.CivicAssertion(
        assertion_id=aid,
        status=status,
        significance="ONCOGENIC",
        disease="Acute Myeloid Leukemia",
        gene="FLT3",
        variant=variant,
        caid=caid,
    )


def _predictive_with_civic(monkeypatch: pytest.MonkeyPatch, index) -> dict:
    monkeypatch.setattr(civic_assertions, "load_civic_index", lambda: index)
    body = client.get("/summarizeEvidence", params={"variant": "NM_004119.3:c.2073T>G"}).json()
    return body["oncogenicityEvidence"]["predictive"]


def _predictive_with_clinvar(monkeypatch: pytest.MonkeyPatch, summaries: dict) -> dict:
    monkeypatch.setattr(predictive, "search_clinvar_variation_ids", lambda query, retmax=100: list(summaries))
    monkeypatch.setattr(predictive, "fetch_clinvar_summaries", lambda variation_ids: summaries)
    body = client.get("/summarizeEvidence", params={"variant": "NM_004119.3:c.2073T>G"}).json()
    return body["oncogenicityEvidence"]["predictive"]


def test_clinvar_os1_ignores_aliases_from_other_isoforms(monkeypatch: pytest.MonkeyPatch) -> None:
    # The alias list contains F691L, but the record's own (title) change is at another position.
    predictive_evidence = _predictive_with_clinvar(
        monkeypatch,
        {
            "1": {
                "protein_change": "F691L, F850L",
                "oncogenicity_classification": {"description": "Oncogenic"},
                "title": "NM_004119.3(FLT3):c.2550T>G (p.Phe850Leu)",
            }
        },
    )
    assert predictive_evidence["evidenceCode"] is None


def test_clinvar_om4_requires_missense_candidate_at_same_residue(monkeypatch: pytest.MonkeyPatch) -> None:
    nonsense = {
        "1": {
            "protein_change": "F691*",
            "oncogenicity_classification": {"description": "Oncogenic"},
            "title": "NM_004119.3(FLT3):c.2073T>A (p.Phe691Ter)",
        }
    }
    assert _predictive_with_clinvar(monkeypatch, nonsense)["evidenceCode"] is None

    missense = {
        "2": {
            "protein_change": "F691I",
            "oncogenicity_classification": {"description": "Likely oncogenic"},
            "title": "NM_004119.3(FLT3):c.2071T>A (p.Phe691Ile)",
        }
    }
    predictive_evidence = _predictive_with_clinvar(monkeypatch, missense)
    assert predictive_evidence["evidenceCode"] == "OM4"
    assert predictive_evidence["matchedData"]["matchedProteinChange"] == "F691I"


def test_os1_from_civic_assertion_on_same_protein_change(monkeypatch: pytest.MonkeyPatch) -> None:
    assertion = _civic_assertion("F691L")
    index = civic_assertions.CivicIndex(by_caid={}, by_change={("FLT3", "F691L"): (assertion,)}, by_residue={})
    predictive_evidence = _predictive_with_civic(monkeypatch, index)
    assert predictive_evidence["evidenceCode"] == "OS1"
    assert predictive_evidence["score"] == 4
    assert predictive_evidence["matchedData"]["establishedBy"] == ["CIViC"]
    assert predictive_evidence["matchedData"]["civicAssertions"][0] == {
        "assertionId": "AID900",
        "status": "Submitted",
        "significance": "Oncogenic",
        "disease": "Acute Myeloid Leukemia",
        "gene": "FLT3",
        "variant": "F691L",
        "caid": "",
        "matchedBy": "protein_change",
    }
    assert predictive_evidence["evidenceStatement"] == (
        "Same amino acid change as a variant established as oncogenic by a CIViC "
        "oncogenicity assertion (AID900, Submitted)."
    )


def test_os1_from_civic_assertion_matched_by_caid(monkeypatch: pytest.MonkeyPatch) -> None:
    assertion = _civic_assertion("Phe691Leu (alternate name)", caid="CA16602564")
    index = civic_assertions.CivicIndex(by_caid={"CA16602564": (assertion,)}, by_change={}, by_residue={})
    predictive_evidence = _predictive_with_civic(monkeypatch, index)
    assert predictive_evidence["evidenceCode"] == "OS1"
    assert predictive_evidence["matchedData"]["civicAssertions"][0]["matchedBy"] == "caid"


def test_os1_records_both_clinvar_and_civic(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(predictive, "search_clinvar_variation_ids", lambda query, retmax=100: ["1"])
    monkeypatch.setattr(
        predictive,
        "fetch_clinvar_summaries",
        lambda variation_ids: {
            "1": {
                "protein_change": "F691L",
                "oncogenicity_classification": {"description": "Oncogenic"},
                "title": "NM_004119.3(FLT3):c.2073T>G (p.Phe691Leu)",
            }
        },
    )
    assertion = _civic_assertion("F691L", status="ACCEPTED")
    index = civic_assertions.CivicIndex(by_caid={}, by_change={("FLT3", "F691L"): (assertion,)}, by_residue={})
    predictive_evidence = _predictive_with_civic(monkeypatch, index)
    assert predictive_evidence["evidenceCode"] == "OS1"
    assert predictive_evidence["matchedData"]["establishedBy"] == ["ClinVar", "CIViC"]
    assert predictive_evidence["matchedData"]["matchedVariationId"] == "1"
    assert predictive_evidence["evidenceStatement"].endswith("(AID900, Accepted).")


def test_os1_from_civic_applies_even_when_clinvar_lookup_fails(monkeypatch: pytest.MonkeyPatch) -> None:
    def failing_search(query, retmax=100):
        raise predictive.ClinVarLookupError("down")

    monkeypatch.setattr(predictive, "search_clinvar_variation_ids", failing_search)
    assertion = _civic_assertion("F691L")
    index = civic_assertions.CivicIndex(by_caid={}, by_change={("FLT3", "F691L"): (assertion,)}, by_residue={})
    predictive_evidence = _predictive_with_civic(monkeypatch, index)
    assert predictive_evidence["evidenceCode"] == "OS1"
    assert "os1LookupFailed" not in predictive_evidence["matchedData"]


def test_om4_from_civic_assertion_at_same_residue(monkeypatch: pytest.MonkeyPatch) -> None:
    other_change = _civic_assertion("F691I", aid="AID901")
    index = civic_assertions.CivicIndex(by_caid={}, by_change={("FLT3", "F691I"): (other_change,)}, by_residue={("FLT3", "F691"): (other_change,)})
    predictive_evidence = _predictive_with_civic(monkeypatch, index)
    assert predictive_evidence["evidenceCode"] == "OM4"
    assert predictive_evidence["score"] == 2
    assert predictive_evidence["matchedData"]["establishedBy"] == ["CIViC"]
    assert predictive_evidence["matchedData"]["civicAssertions"][0]["variant"] == "F691I"
    assert predictive_evidence["evidenceStatement"] == (
        "Missense variant at an amino acid residue where a different missense variant is established "
        "as oncogenic by a CIViC oncogenicity assertion (AID901, Submitted)."
    )


def test_civic_index_keeps_only_oncogenic_single_gene_variants(monkeypatch: pytest.MonkeyPatch, tmp_path) -> None:
    header = "assertionId\tstatus\tsignificance\tdirection\tdisease\tmolecularProfile\tvariantCount\tvariantType\tgene\tvariant\tcaid\n"
    rows = [
        "AID1\tACCEPTED\tONCOGENIC\tSUPPORTS\tAML\tFLT3 D835Y\t1\tGeneVariant\tFLT3\tD835Y\tCA1\n",
        "AID2\tSUBMITTED\tLIKELY_ONCOGENIC\tSUPPORTS\tAML\tFLT3 N841I\t1\tGeneVariant\tFLT3\tN841I\t\n",
        "AID3\tACCEPTED\tBENIGN\tSUPPORTS\tCancer\tFLT3 X\t1\tGeneVariant\tFLT3\tD835A\tCA3\n",
        "AID4\tACCEPTED\tONCOGENIC\tSUPPORTS\tCancer\tLMNA::NTRK1\t1\tFusionVariant\tNTRK1\tFusion\t\n",
        "AID5\tACCEPTED\tONCOGENIC\tSUPPORTS\tCancer\tA and B\t2\tGeneVariant\tKRAS\tG12D\tCA5\n",
        "AID6\tACCEPTED\tONCOGENIC\tSUPPORTS\tCancer\tRET del\t1\tGeneVariant\tRET\tE632_L633del\tCA6\n",
    ]
    path = tmp_path / "assertions.tsv"
    path.write_text(header + "".join(rows), encoding="utf-8")
    monkeypatch.setattr(civic_assertions, "CIVIC_ASSERTIONS_PATH", path)
    REAL_LOAD_CIVIC_INDEX.cache_clear()
    try:
        index = REAL_LOAD_CIVIC_INDEX()
    finally:
        REAL_LOAD_CIVIC_INDEX.cache_clear()
    assert set(index.by_change) == {("FLT3", "D835Y"), ("FLT3", "N841I")}
    assert set(index.by_caid) == {"CA1", "CA6"}  # indel indexed by CAID only
    assert set(index.by_residue) == {("FLT3", "D835"), ("FLT3", "N841")}


def test_predictive_os1_rejects_same_residue_different_protein_change(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(
        predictive,
        "search_clinvar_variation_ids",
        lambda query, retmax=100: ["13964"],
    )
    monkeypatch.setattr(
        predictive,
        "fetch_clinvar_summaries",
        lambda variation_ids: {
            "13964": {
                "protein_change": "G464E, G427E, G442E, G504E, G412E, G467E, G376E, G430E",
                "oncogenicity_classification": {"description": "Oncogenic"},
                "title": "NM_004333.6(BRAF):c.1391G>A (p.Gly464Glu)",
            }
        },
    )

    braf_record = {
        **CLINGEN_SAMPLE_RECORD,
        "transcriptAlleles": [
            {
                "geneSymbol": "BRAF",
                "geneNCBI_id": 673,
                "hgvs": ["NM_004333.6:c.1391G>T"],
                "genomeAlignments": [
                    {
                        "referenceGenome": "GRCh37",
                        "chromosome": "7",
                        "start": 140453135,
                        "end": 140453135,
                    }
                ],
                "proteinEffect": {
                    "hgvs": "NP_004324.2:p.Gly464Val",
                    "hgvsWellDefined": "NP_004324.2:p.Gly464Val",
                },
                "MANE": {
                    "maneStatus": "MANE Select",
                    "nucleotide": {
                        "RefSeq": {
                            "hgvs": "NM_004333.6:c.1391G>T",
                        }
                    },
                    "protein": {
                        "RefSeq": {
                            "hgvs": "NP_004324.2:p.Gly464Val",
                        }
                    },
                },
            }
        ],
    }

    original_fetch = variant_normalizer.fetch_allele_registry_record
    try:
        variant_normalizer.fetch_allele_registry_record = lambda submitted_variant: braf_record
        response = client.get(
            "/summarizeEvidence",
            params={"variant": "NC_000007.14:g.140781617C>A"},
        )
    finally:
        variant_normalizer.fetch_allele_registry_record = original_fetch

    assert response.status_code == 200
    body = response.json()
    predictive_evidence = body["oncogenicityEvidence"]["predictive"]
    assert predictive_evidence["score"] == 2
    assert predictive_evidence["evidenceCode"] == "OM4"
    assert predictive_evidence["evidenceStatement"] == (
        "Missense variant at an amino acid residue where a different somatic "
        "oncogenic missense variant is established in ClinVar."
    )


def test_predictive_om4_matches_different_same_residue_oncogenic_variant(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def fake_search_clinvar_variation_ids(query: str, retmax: int = 100) -> list[str]:
        if query == "BRAF[gene] AND G464V[varnam]":
            return []
        if query == "BRAF[gene] AND Gly464Val[varnam]":
            return []
        if query == "BRAF[gene] AND G464[varnam]":
            return ["13964"]
        if query == "BRAF[gene] AND Gly464[varnam]":
            return ["13964"]
        return []

    monkeypatch.setattr(
        predictive,
        "search_clinvar_variation_ids",
        fake_search_clinvar_variation_ids,
    )
    monkeypatch.setattr(
        predictive,
        "fetch_clinvar_summaries",
        lambda variation_ids: {
            "13964": {
                "protein_change": "G464E, G427E, G442E, G504E, G412E, G467E, G376E, G430E",
                "oncogenicity_classification": {"description": "Likely oncogenic"},
                "title": "NM_004333.6(BRAF):c.1391G>A (p.Gly464Glu)",
            }
        },
    )

    braf_record = {
        **CLINGEN_SAMPLE_RECORD,
        "transcriptAlleles": [
            {
                "geneSymbol": "BRAF",
                "geneNCBI_id": 673,
                "hgvs": ["NM_004333.6:c.1391G>T"],
                "genomeAlignments": [
                    {
                        "referenceGenome": "GRCh37",
                        "chromosome": "7",
                        "start": 140453135,
                        "end": 140453135,
                    }
                ],
                "proteinEffect": {
                    "hgvs": "NP_004324.2:p.Gly464Val",
                    "hgvsWellDefined": "NP_004324.2:p.Gly464Val",
                },
                "MANE": {
                    "maneStatus": "MANE Select",
                    "nucleotide": {
                        "RefSeq": {
                            "hgvs": "NM_004333.6:c.1391G>T",
                        }
                    },
                    "protein": {
                        "RefSeq": {
                            "hgvs": "NP_004324.2:p.Gly464Val",
                        }
                    },
                },
            }
        ],
    }

    original_fetch = variant_normalizer.fetch_allele_registry_record
    try:
        variant_normalizer.fetch_allele_registry_record = lambda submitted_variant: braf_record
        response = client.get(
            "/summarizeEvidence",
            params={"variant": "NC_000007.14:g.140781617C>A"},
        )
    finally:
        variant_normalizer.fetch_allele_registry_record = original_fetch

    assert response.status_code == 200
    body = response.json()
    predictive_evidence = body["oncogenicityEvidence"]["predictive"]
    assert predictive_evidence["score"] == 2
    assert predictive_evidence["evidenceCode"] == "OM4"
    assert predictive_evidence["matchedData"]["matchedVariationId"] == "13964"
    assert predictive_evidence["matchedData"]["matchedRule"] == "OM4"


def test_get_ncbi_json_retries_after_429(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    calls = {"count": 0}

    def fake_get(url: str, params: dict, timeout: float) -> httpx.Response:
        calls["count"] += 1
        request = httpx.Request("GET", url, params=params)
        if calls["count"] == 1:
            response = httpx.Response(
                429,
                request=request,
                headers={"Retry-After": "0"},
                json={"error": "API rate limit exceeded"},
            )
            raise httpx.HTTPStatusError(
                "Client error '429 Too Many Requests'",
                request=request,
                response=response,
            )
        return httpx.Response(
            200,
            request=request,
            json={"esearchresult": {"idlist": ["12345"]}},
        )

    monkeypatch.setattr(predictive, "_pace_ncbi_request", lambda: None)
    monkeypatch.setattr(predictive.time, "sleep", lambda seconds: None)
    monkeypatch.setattr(predictive, "_get_ncbi_max_retries", lambda: 1)
    monkeypatch.setattr(predictive.httpx, "get", fake_get)

    payload = predictive._get_ncbi_json(
        predictive.CLINVAR_ESEARCH_URL,
        {"db": "clinvar", "term": "FLT3[gene] AND Y842[varnam]", "retmode": "json", "retmax": 100, "tool": "oncogenicity-predictor"},
    )

    assert payload == {"esearchresult": {"idlist": ["12345"]}}
    assert calls["count"] == 2


def test_get_ncbi_json_raises_after_exhausted_429_retries(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def fake_get(url: str, params: dict, timeout: float) -> httpx.Response:
        request = httpx.Request("GET", url, params=params)
        response = httpx.Response(
            429,
            request=request,
            headers={"Retry-After": "0"},
            json={"error": "API rate limit exceeded"},
        )
        raise httpx.HTTPStatusError(
            "Client error '429 Too Many Requests'",
            request=request,
            response=response,
        )

    monkeypatch.setattr(predictive, "_pace_ncbi_request", lambda: None)
    monkeypatch.setattr(predictive.time, "sleep", lambda seconds: None)
    monkeypatch.setattr(predictive, "_get_ncbi_max_retries", lambda: 1)
    monkeypatch.setattr(predictive.httpx, "get", fake_get)

    with pytest.raises(predictive.ClinVarLookupError):
        predictive._get_ncbi_json(
            predictive.CLINVAR_ESEARCH_URL,
            {"db": "clinvar", "term": "FLT3[gene] AND Y842[varnam]", "retmode": "json", "retmax": 100, "tool": "oncogenicity-predictor"},
        )


def test_scoring_interactions_suppress_om2_when_ovs1_is_present() -> None:
    evidence = OncogenicityEvidence(
        population=EvidenceResult(
            score=0,
            evidenceCode=None,
            evidenceStatement="Population evidence did not meet current scoring criteria.",
            status="applied",
        ),
        computational=EvidenceResult(
            score=0,
            evidenceCode=None,
            evidenceStatement="Computational evidence did not meet current scoring criteria.",
            status="applied",
        ),
        hotspots=EvidenceResult(
            score=0,
            evidenceCode=None,
            evidenceStatement="Hotspots evidence did not meet current scoring criteria.",
            status="applied",
        ),
        predictive=EvidenceResult(
            score=2,
            evidenceCode="OM2",
            evidenceStatement="inframe_deletion variant in known tumor suppressor gene TP53.",
            status="applied",
        ),
        om1=EvidenceResult(
            score=0,
            evidenceCode=None,
            evidenceStatement="OM1 evidence did not meet current scoring criteria.",
            status="applied",
        ),
        op2=EvidenceResult(
            score=0,
            evidenceCode=None,
            evidenceStatement="OP2 evidence did not meet current scoring criteria.",
            status="applied",
        ),
        functional=EvidenceResult(
            score=8,
            evidenceCode="OVS1",
            evidenceStatement="frameshift_variant in known tumor suppressor gene TP53.",
            status="applied",
        ),
    )

    suppressed = apply_evidence_interaction_rules(evidence.model_copy(update={
        "functional": EvidenceResult(
            score=0,
            evidenceCode=None,
            evidenceStatement="Functional evidence did not meet current scoring criteria.",
            status="applied",
        ),
        "predictive": EvidenceResult(
            score=8,
            evidenceCode="OVS1",
            evidenceStatement="frameshift_variant in known tumor suppressor gene TP53.",
            status="applied",
        ),
    }))

    assert suppressed.predictive.status == "applied"
    assert suppressed.predictive.evidenceCode == "OVS1"

    suppressed_om2 = apply_evidence_interaction_rules(
        evidence.model_copy(
            update={
                "predictive": EvidenceResult(
                    score=2,
                    evidenceCode="OM2",
                    evidenceStatement="inframe_deletion variant in known tumor suppressor gene TP53.",
                    status="applied",
                ),
                "functional": EvidenceResult(
                    score=0,
                    evidenceCode=None,
                    evidenceStatement="Functional evidence did not meet current scoring criteria.",
                    status="applied",
                ),
                "om1": EvidenceResult(
                    score=8,
                    evidenceCode="OVS1",
                    evidenceStatement="frameshift_variant in known tumor suppressor gene TP53.",
                    status="applied",
                ),
            }
        )
    )

    assert suppressed_om2.predictive.status == "suppressed"
    assert suppressed_om2.predictive.score == 2
    assert suppressed_om2.predictive.suppressionReason == "Suppressed because OVS1 is applicable."


def test_predictive_ovs1_applies_for_frameshift_in_tsg() -> None:
    tsg_record = {
        **CLINGEN_SAMPLE_RECORD,
        "transcriptAlleles": [
            {
                **CLINGEN_SAMPLE_RECORD["transcriptAlleles"][0],
                "geneSymbol": "TP53",
                "geneNCBI_id": 7157,
                "hgvs": ["NM_000546.6:c.375_376del"],
            }
        ],
    }
    frameshift_record = {
        **VEP_SAMPLE_RECORD,
        "most_severe_consequence": "frameshift_variant",
        "transcript_consequences": [
            {
                **VEP_SAMPLE_RECORD["transcript_consequences"][0],
                "transcript_id": "NM_000546.6",
                "consequence_terms": ["frameshift_variant"],
                "gene_symbol": "TP53",
                "hgvsc": "NM_000546.6:c.375_376del",
                "hgvsp": "NP_000537.3:p.Lys125fs",
            }
        ],
    }

    monkeypatch_context = pytest.MonkeyPatch()
    monkeypatch_context.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: frameshift_record,
    )
    try:
        original_fetch = variant_normalizer.fetch_allele_registry_record
        variant_normalizer.fetch_allele_registry_record = lambda submitted_variant: tsg_record
        response = client.get(
            "/summarizeEvidence",
            params={"variant": "NM_000546.6:c.375_376del"},
        )
    finally:
        variant_normalizer.fetch_allele_registry_record = original_fetch
        monkeypatch_context.undo()

    assert response.status_code == 200
    body = response.json()
    predictive_evidence = body["oncogenicityEvidence"]["predictive"]
    assert predictive_evidence["score"] == 8
    assert predictive_evidence["evidenceCode"] == "OVS1"
    assert predictive_evidence["matchedData"]["geneRole"] == "tsg"


def test_predictive_om2_applies_for_inframe_deletion_in_oncogene() -> None:
    inframe_deletion_record = {
        **VEP_SAMPLE_RECORD,
        "most_severe_consequence": "inframe_deletion",
        "transcript_consequences": [
            {
                **VEP_SAMPLE_RECORD["transcript_consequences"][0],
                "consequence_terms": ["inframe_deletion"],
                "protein_start": 691,
                "protein_end": 691,
                "amino_acids": "F/-",
                "hgvsp": "NP_004110.2:p.Phe691del",
            }
        ],
    }

    monkeypatch_context = pytest.MonkeyPatch()
    monkeypatch_context.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: inframe_deletion_record,
    )
    try:
        response = client.get(
            "/summarizeEvidence",
            params={"variant": "NM_004119.3:c.2073_2075del"},
        )
    finally:
        monkeypatch_context.undo()

    assert response.status_code == 200
    body = response.json()
    predictive_evidence = body["oncogenicityEvidence"]["predictive"]
    assert predictive_evidence["score"] == 2
    assert predictive_evidence["evidenceCode"] == "OM2"
    assert predictive_evidence["evidenceStatement"] == "inframe_deletion variant in known cancer gene FLT3."
    assert predictive_evidence["matchedData"]["geneRole"] == "oncogene"


def test_predictive_sbp2_applies_for_low_phylo_p_synonymous_variant() -> None:
    synonymous_record = {
        **VEP_SAMPLE_RECORD,
        "most_severe_consequence": "synonymous_variant",
        "transcript_consequences": [
            {
                **VEP_SAMPLE_RECORD["transcript_consequences"][0],
                "consequence_terms": ["synonymous_variant"],
                "hgvsp": "NP_004110.2:p.Phe691=",
                "phylop100way_vertebrate": 1.2,
                "cadd_phred": 10.1,
                "cadd_raw": 0.1,
            }
        ],
    }

    monkeypatch_context = pytest.MonkeyPatch()
    monkeypatch_context.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: synonymous_record,
    )
    try:
        response = client.get(
            "/summarizeEvidence",
            params={"variant": "NM_004119.3:c.2073T>C"},
        )
    finally:
        monkeypatch_context.undo()

    assert response.status_code == 200
    body = response.json()
    predictive_evidence = body["oncogenicityEvidence"]["predictive"]
    assert predictive_evidence["score"] == -1
    assert predictive_evidence["evidenceCode"] == "SBP2"
    assert predictive_evidence["evidenceStatement"] == (
        "Synonymous variant with low conservation scores in FLT3 (SpliceAI unavailable; splicing impact not assessed)."
    )
    assert predictive_evidence["matchedData"]["phyloP100wayVertebrate"] == 1.2
    assert predictive_evidence["matchedData"]["sbp2SplicingCheck"] == "spliceai_unavailable"


def _summarize_with_vep_record(record: dict, variant: str = "NM_004119.3:c.2073T>C") -> dict:
    monkeypatch_context = pytest.MonkeyPatch()
    monkeypatch_context.setattr(variant_annotator, "fetch_vep_annotation_record", lambda normalized_variant: record)
    try:
        response = client.get("/summarizeEvidence", params={"variant": variant})
    finally:
        monkeypatch_context.undo()
    assert response.status_code == 200
    return response.json()


def _vep_record_with(transcript_overrides: dict, consequence: str = "missense_variant") -> dict:
    return {
        **VEP_SAMPLE_RECORD,
        "most_severe_consequence": consequence,
        "transcript_consequences": [
            {**VEP_SAMPLE_RECORD["transcript_consequences"][0], "consequence_terms": [consequence], **transcript_overrides}
        ],
    }


def _spliceai(max_score: float) -> dict:
    return {"DS_AG": 0.0, "DS_AL": 0.01, "DS_DG": 0.0, "DS_DL": max_score, "DP_AG": 1, "DP_AL": 2, "DP_DG": 3, "DP_DL": 4, "SYMBOL": "FLT3"}


SYNONYMOUS_OVERRIDES = {"hgvsp": "NP_004110.2:p.Phe691=", "phylop100way_vertebrate": 1.2, "cadd_phred": 10.1, "cadd_raw": 0.1}


def test_spliceai_scores_are_extracted_into_computational_annotation() -> None:
    record = _vep_record_with({"spliceai": _spliceai(0.58)})
    monkeypatch_context = pytest.MonkeyPatch()
    monkeypatch_context.setattr(variant_annotator, "fetch_vep_annotation_record", lambda normalized_variant: record)
    try:
        body = client.get("/annotateVariant", params={"variant": "NM_004119.3:c.2073T>G"}).json()
    finally:
        monkeypatch_context.undo()
    assert body["computationalAnnotation"]["spliceAi"] == {
        "dsAg": 0.0,
        "dsAl": 0.01,
        "dsDg": 0.0,
        "dsDl": 0.58,
        "maxDeltaScore": 0.58,
    }


def test_sbp2_applies_when_spliceai_predicts_no_splicing_impact() -> None:
    body = _summarize_with_vep_record(
        _vep_record_with({**SYNONYMOUS_OVERRIDES, "spliceai": _spliceai(0.05)}, "synonymous_variant")
    )
    predictive = body["oncogenicityEvidence"]["predictive"]
    assert predictive["evidenceCode"] == "SBP2"
    assert predictive["score"] == -1
    assert predictive["evidenceStatement"] == (
        "Synonymous variant with low conservation scores and no predicted splicing impact in FLT3 "
        "(SpliceAI max delta score 0.05)."
    )
    assert predictive["matchedData"]["sbp2SplicingCheck"] == "no_predicted_impact"


def test_sbp2_blocked_when_spliceai_exceeds_no_impact_threshold() -> None:
    body = _summarize_with_vep_record(
        _vep_record_with({**SYNONYMOUS_OVERRIDES, "spliceai": _spliceai(0.15)}, "synonymous_variant")
    )
    predictive = body["oncogenicityEvidence"]["predictive"]
    assert predictive["evidenceCode"] is None
    assert predictive["score"] == 0
    assert predictive["matchedData"]["sbp2SplicingCheck"] == "predicted_impact"
    assert predictive["matchedData"]["spliceAiMaxDeltaScore"] == 0.15
    # 0.15 is between the thresholds: neither SBP2 nor the OP1 splicing line.
    assert body["oncogenicityEvidence"]["computational"]["evidenceCode"] is None


def test_op1_applies_from_spliceai_when_cadd_is_low() -> None:
    body = _summarize_with_vep_record(
        _vep_record_with({**SYNONYMOUS_OVERRIDES, "spliceai": _spliceai(0.20)}, "synonymous_variant")
    )
    computational = body["oncogenicityEvidence"]["computational"]
    assert computational["evidenceCode"] == "OP1"
    assert computational["score"] == 1
    assert computational["matchedData"]["op1Lines"] == ["SpliceAI"]
    assert computational["evidenceStatement"] == (
        "SpliceAI predicts a splicing effect for this variant "
        "(max delta score 0.20; CADD PHRED 10.1; most severe consequence synonymous_variant)."
    )


def test_op1_records_both_lines_and_prevents_sbp1() -> None:
    body = _summarize_with_vep_record(
        _vep_record_with({"spliceai": _spliceai(0.9)}), variant="NM_004119.3:c.2073T>G"
    )
    computational = body["oncogenicityEvidence"]["computational"]
    assert computational["evidenceCode"] == "OP1"
    assert computational["matchedData"]["op1Lines"] == ["CADD", "SpliceAI"]

    low_cadd_benign = _summarize_with_vep_record(
        _vep_record_with({"cadd_phred": 5.0, "fathmm-xf_coding_pred": "N", "spliceai": _spliceai(0.5)}),
        variant="NM_004119.3:c.2073T>G",
    )
    computational = low_cadd_benign["oncogenicityEvidence"]["computational"]
    assert computational["evidenceCode"] == "OP1"
    assert computational["matchedData"]["op1Lines"] == ["SpliceAI"]


def test_op1_from_spliceai_applies_even_without_cadd() -> None:
    overrides = {"spliceai": _spliceai(0.3)}
    record = _vep_record_with(overrides)
    for row in record["transcript_consequences"]:
        row.pop("cadd_phred", None)
        row.pop("cadd_raw", None)
    body = _summarize_with_vep_record(record, variant="NM_004119.3:c.2073T>G")
    computational = body["oncogenicityEvidence"]["computational"]
    assert computational["evidenceCode"] == "OP1"
    assert computational["evidenceStatement"].endswith("CADD unavailable; most severe consequence missense_variant).")


def test_predict_single_returns_hotspot_component_when_hotspot_matches() -> None:
    monkeypatch_context = pytest.MonkeyPatch()
    monkeypatch_context.setattr(hotspots, "_get_hotspot_index", lambda: FAKE_HOTSPOT_INDEX)
    try:
        response = client.get(
            "/predictOncogenicity",
            params={"variant": "NM_004119.3:c.2073T>G"},
        )
    finally:
        monkeypatch_context.undo()

    assert response.status_code == 200
    body = _single_observation(response)
    assert body["valueInteger"] == 6
    assert body["interpretation"][0]["coding"][0]["code"] == "Likely Oncogenic"

    hotspot_component = _component_by_code(body, "hotspots-evidence")
    assert hotspot_component["valueInteger"] == 4
    assert hotspot_component["interpretation"][0]["coding"][0]["code"] == "OS3"
    assert hotspot_component["interpretation"][0]["text"] == (
        "Located in Cancer Hotspots with at least 50 observed mutations (75) "
        "and at least 10 occurrences of the same protein event (12)."
    )


def _hotspots_evidence(monkeypatch: pytest.MonkeyPatch, hotspot_index, supplement) -> dict:
    monkeypatch.setattr(hotspots, "_get_hotspot_index", lambda: hotspot_index)
    monkeypatch.setattr(hotspots, "_get_supplement_index", lambda: supplement)
    body = client.get("/summarizeEvidence", params={"variant": "NM_004119.3:c.2073T>G"}).json()
    return body["oncogenicityEvidence"]["hotspots"]


def test_hotspot_supplement_alone_supplies_os3(monkeypatch: pytest.MonkeyPatch) -> None:
    supplement = hotspots.SupplementIndex(
        change_patients={("FLT3", "F691L"): 28}, residue_patients={("FLT3", "F691"): 66}
    )
    evidence = _hotspots_evidence(monkeypatch, EMPTY_HOTSPOT_INDEX, supplement)
    assert evidence["evidenceCode"] == "OS3"
    assert evidence["matchedData"]["countSources"] == {
        "residue": "cBioPortal supplement",
        "change": "cBioPortal supplement",
    }
    assert evidence["evidenceStatement"] == (
        "Located in a cancer hotspot with at least 50 observed mutations at the residue "
        "(66, cBioPortal supplement) and at least 10 occurrences of the same protein event (28, cBioPortal supplement)."
    )


def test_hotspot_counts_take_the_higher_source_per_residue_and_change(monkeypatch: pytest.MonkeyPatch) -> None:
    # Cancer Hotspots alone: residue 75, change 3 -> OP3. Supplement raises the change count to 12 -> OS3.
    weak_change_index = hotspots.HotspotIndex(
        snv_by_gene={
            "FLT3": (
                hotspots.SnpHotspotRecord(
                    gene="FLT3", position=691, ref_amino_acid="F", alt_amino_acid="L", mutation_count=75, variant_count=3
                ),
            )
        },
        indel_by_gene={},
    )
    supplement = hotspots.SupplementIndex(
        change_patients={("FLT3", "F691L"): 12}, residue_patients={("FLT3", "F691"): 20}
    )
    evidence = _hotspots_evidence(monkeypatch, weak_change_index, supplement)
    assert evidence["evidenceCode"] == "OS3"
    assert evidence["matchedData"]["mutationCount"] == 75
    assert evidence["matchedData"]["variantCount"] == 12
    assert evidence["matchedData"]["countSources"] == {"residue": "Cancer Hotspots", "change": "cBioPortal supplement"}


def test_hotspot_supplement_never_supplies_op3(monkeypatch: pytest.MonkeyPatch) -> None:
    # Only a residue count for a different change: no evidence from the supplement.
    supplement = hotspots.SupplementIndex(change_patients={("FLT3", "F691S"): 40}, residue_patients={("FLT3", "F691"): 60})
    evidence = _hotspots_evidence(monkeypatch, EMPTY_HOTSPOT_INDEX, supplement)
    assert evidence["evidenceCode"] is None
    assert evidence["score"] == 0


def test_hotspot_cancer_hotspots_only_keeps_v1_statement(monkeypatch: pytest.MonkeyPatch) -> None:
    evidence = _hotspots_evidence(monkeypatch, FAKE_HOTSPOT_INDEX, hotspots.EMPTY_SUPPLEMENT_INDEX)
    assert evidence["evidenceCode"] == "OS3"
    assert evidence["evidenceStatement"].startswith("Located in Cancer Hotspots with at least 50 observed mutations (75)")


def test_noncoding_hotspot_matches_genomic_hgvs_without_gene_symbol(monkeypatch: pytest.MonkeyPatch) -> None:
    record = hotspots.NonCodingHotspotRecord(
        gene="TERT",
        region="promoter",
        genomic_hgvs_grch38="NC_000013.11:g.28027222A>C",  # the stubbed variant's GRCh38 HGVS
        transcript_hgvs="NM_198253.3:c.-124C>T",
        common_name="C228T",
        position_total_samples=995,
        same_change_samples=965,
        source="test",
    )
    monkeypatch.setattr(hotspots, "_get_noncoding_index", lambda: {record.genomic_hgvs_grch38: record})
    evidence = client.get("/summarizeEvidence", params={"variant": "NM_004119.3:c.2073T>G"}).json()[
        "oncogenicityEvidence"
    ]["hotspots"]
    assert evidence["evidenceCode"] == "OS3"
    assert evidence["matchedData"]["gene"] == "TERT"
    assert evidence["matchedData"]["commonName"] == "C228T"


def test_noncoding_table_rows_build_clingen_style_hgvs() -> None:
    assert hotspots._grch38_genomic_hgvs("chr5", "1295113", "G", "A") == "NC_000005.10:g.1295113G>A"
    assert hotspots._grch38_genomic_hgvs("chr5", "1295127", "GG", "AA") == "NC_000005.10:g.1295127_1295128delinsAA"
    assert hotspots._grch38_genomic_hgvs("chr5", "1295127", "G", "AA") is None


def test_summarize_evidence_returns_hotspot_match_data_when_present() -> None:
    monkeypatch_context = pytest.MonkeyPatch()
    monkeypatch_context.setattr(hotspots, "_get_hotspot_index", lambda: FAKE_HOTSPOT_INDEX)
    try:
        response = client.get(
            "/summarizeEvidence",
            params={"variant": "NM_004119.3:c.2073T>G"},
        )
    finally:
        monkeypatch_context.undo()

    assert response.status_code == 200
    body = response.json()
    assert body["overallScore"] == 6
    assert body["overallClassification"] == "Likely Oncogenic"
    assert body["oncogenicityEvidence"]["hotspots"]["evidenceCode"] == "OS3"
    assert body["oncogenicityEvidence"]["hotspots"]["matchedData"]["gene"] == "FLT3"
    assert body["oncogenicityEvidence"]["hotspots"]["matchedData"]["position"] == 691
    assert body["oncogenicityEvidence"]["hotspots"]["matchedData"]["proteinHgvs"] == "p.F691L"


def test_os1_suppresses_os3_in_summary_and_fhir(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(hotspots, "_get_hotspot_index", lambda: FAKE_HOTSPOT_INDEX)
    monkeypatch.setattr(predictive, "search_clinvar_variation_ids", lambda query, retmax=100: ["40364"])
    monkeypatch.setattr(
        predictive,
        "fetch_clinvar_summaries",
        lambda variation_ids: {
            "40364": {
                "protein_change": "F691L",
                "oncogenicity_classification": {"description": "Oncogenic"},
                "title": "NM_004119.3(FLT3):c.2073T>G (p.Phe691Leu)",
            }
        },
    )

    summary_response = client.get(
        "/summarizeEvidence",
        params={"variant": "NM_004119.3:c.2073T>G"},
    )
    predict_response = client.get(
        "/predictOncogenicity",
        params={"variant": "NM_004119.3:c.2073T>G"},
    )

    assert summary_response.status_code == 200
    summary_body = summary_response.json()
    assert summary_body["overallScore"] == 6
    assert summary_body["overallClassification"] == "Likely Oncogenic"
    assert summary_body["oncogenicityEvidence"]["predictive"]["evidenceCode"] == "OS1"
    assert summary_body["oncogenicityEvidence"]["predictive"]["status"] == "applied"
    assert summary_body["oncogenicityEvidence"]["hotspots"]["evidenceCode"] == "OS3"
    assert summary_body["oncogenicityEvidence"]["hotspots"]["status"] == "suppressed"
    assert summary_body["oncogenicityEvidence"]["hotspots"]["score"] == 4
    assert summary_body["oncogenicityEvidence"]["hotspots"]["suppressionReason"] == (
        "Suppressed because OS1 is applicable."
    )

    assert predict_response.status_code == 200
    predict_body = _single_observation(predict_response)
    assert predict_body["valueInteger"] == 6
    assert _component_codes(predict_body) == [
        "population-evidence",
        "computational-evidence",
        "predictive-evidence",
    ]


def test_hotspot_indel_match_uses_protein_hgvs_bounds_before_vep_positions() -> None:
    indel_index = hotspots.HotspotIndex(
        snv_by_gene={},
        indel_by_gene={
            "EGFR": (
                hotspots.IndelHotspotRecord(
                    gene="EGFR",
                    hotspot_position="745-759",
                    event="E746_A750del",
                    event_start=746,
                    event_end=750,
                    mutation_count=156,
                    variant_count=123,
                ),
            )
        },
    )
    annotated_variant = AnnotatedVariant(
        normalizedVariant=NormalizedVariant(
            submitted_variant="NM_005228.5:c.2235_2249del",
            normalization=NormalizationMetadata(
                source="test",
                queried_variant="NM_005228.5:c.2235_2249del",
            ),
            geneSymbol="EGFR",
        ),
        annotationStatus="complete",
        basicAnnotation=BasicAnnotation(
            mostSevereConsequence="inframe_deletion",
            transcriptConsequences=[
                TranscriptConsequence(
                    transcriptRefSeq="NM_005228.5",
                    consequenceTerms=["inframe_deletion"],
                    proteinStart=745,
                    proteinEnd=750,
                    proteinHgvs="p.E746_A750del",
                    proteinEventType="deletion",
                    isManeSelect=True,
                )
            ],
        ),
        computationalAnnotation=None,
    )

    monkeypatch_context = pytest.MonkeyPatch()
    monkeypatch_context.setattr(hotspots, "_get_hotspot_index", lambda: indel_index)
    try:
        evidence = hotspots.build_hotspots_evidence(annotated_variant)
    finally:
        monkeypatch_context.undo()

    assert evidence.evidenceCode == "OS3"
    assert evidence.score == 4
    assert evidence.matchedData["event"] == "E746_A750del"
    assert evidence.matchedData["proteinStart"] == 745
    assert evidence.matchedData["proteinEnd"] == 750


def test_hotspot_indel_match_still_rejects_event_mismatch() -> None:
    indel_index = hotspots.HotspotIndex(
        snv_by_gene={},
        indel_by_gene={
            "EGFR": (
                hotspots.IndelHotspotRecord(
                    gene="EGFR",
                    hotspot_position="745-759",
                    event="L747_T751del",
                    event_start=747,
                    event_end=751,
                    mutation_count=156,
                    variant_count=9,
                ),
            )
        },
    )
    annotated_variant = AnnotatedVariant(
        normalizedVariant=NormalizedVariant(
            submitted_variant="NM_005228.5:c.2235_2249del",
            normalization=NormalizationMetadata(
                source="test",
                queried_variant="NM_005228.5:c.2235_2249del",
            ),
            geneSymbol="EGFR",
        ),
        annotationStatus="complete",
        basicAnnotation=BasicAnnotation(
            mostSevereConsequence="inframe_deletion",
            transcriptConsequences=[
                TranscriptConsequence(
                    transcriptRefSeq="NM_005228.5",
                    consequenceTerms=["inframe_deletion"],
                    proteinStart=745,
                    proteinEnd=750,
                    proteinHgvs="p.E746_A750del",
                    proteinEventType="deletion",
                    isManeSelect=True,
                )
            ],
        ),
        computationalAnnotation=None,
    )

    monkeypatch_context = pytest.MonkeyPatch()
    monkeypatch_context.setattr(hotspots, "_get_hotspot_index", lambda: indel_index)
    try:
        evidence = hotspots.build_hotspots_evidence(annotated_variant)
    finally:
        monkeypatch_context.undo()

    assert evidence.evidenceCode is None
    assert evidence.score == 0
    assert evidence.evidenceStatement == "Hotspots evidence did not meet current scoring criteria."


def test_non_refseq_protein_effect_is_not_used() -> None:
    non_refseq_record = {
        **CLINGEN_SAMPLE_RECORD,
        "transcriptAlleles": [
            {
                "geneSymbol": "FLT3",
                "geneNCBI_id": 2322,
                "hgvs": ["NM_004119.3:c.2073T>G"],
                "genomeAlignments": [
                    {
                        "referenceGenome": "GRCh37",
                        "chromosome": "13",
                        "start": 28601358,
                        "end": 28601359,
                    }
                ],
                "proteinEffect": {
                    "hgvs": "ENSP00000241453.7:p.Phe691Leu",
                    "hgvsWellDefined": "ENSP00000241453.7:p.Phe691Leu",
                },
                "MANE": {
                    "maneStatus": "MANE Select",
                    "nucleotide": {
                        "RefSeq": {
                            "hgvs": "NM_004119.3:c.2073T>G",
                        }
                    },
                    "protein": {
                        "RefSeq": {
                            "hgvs": "ENSP00000241453.7:p.Phe691Leu",
                        }
                    },
                },
            }
        ],
    }

    normalized_variant = variant_normalizer.normalize_variant("NM_004119.3:c.2073T>G")
    assert normalized_variant.protein.hgvs_protein_full == "NP_004110.2:p.Phe691Leu"

    original_fetch = variant_normalizer.fetch_allele_registry_record
    try:
        variant_normalizer.fetch_allele_registry_record = lambda submitted_variant: non_refseq_record
        normalized_variant = variant_normalizer.normalize_variant("NC_000009.12:g.130714395G>A")
    finally:
        variant_normalizer.fetch_allele_registry_record = original_fetch

    assert normalized_variant.protein.np_accession is None
    assert normalized_variant.protein.hgvs_protein_full is None
    assert normalized_variant.protein.hgvs_3letter is None
    assert normalized_variant.protein.hgvs_1letter is None


def test_normalization_converts_deletion_protein_notation_to_one_letter() -> None:
    deletion_record = {
        **CLINGEN_SAMPLE_RECORD,
        "transcriptAlleles": [
            {
                "geneSymbol": "CFTR",
                "geneNCBI_id": 1080,
                "hgvs": ["NM_000492.4:c.1521_1523delCTT"],
                "genomeAlignments": [
                    {
                        "referenceGenome": "GRCh37",
                        "chromosome": "7",
                        "start": 117559592,
                        "end": 117559594,
                    }
                ],
                "proteinEffect": {
                    "hgvs": "NP_000483.3:p.Phe508del",
                    "hgvsWellDefined": "NP_000483.3:p.Phe508del",
                },
                "MANE": {
                    "maneStatus": "MANE Select",
                    "nucleotide": {
                        "RefSeq": {
                            "hgvs": "NM_000492.4:c.1521_1523delCTT",
                        }
                    },
                    "protein": {
                        "RefSeq": {
                            "hgvs": "NP_000483.3:p.Phe508del",
                        }
                    },
                },
            }
        ],
    }

    original_fetch = variant_normalizer.fetch_allele_registry_record
    try:
        variant_normalizer.fetch_allele_registry_record = lambda submitted_variant: deletion_record
        normalized_variant = variant_normalizer.normalize_variant("NM_000492.4:c.1521_1523delCTT")
    finally:
        variant_normalizer.fetch_allele_registry_record = original_fetch

    assert normalized_variant.protein.hgvs_protein_full == "NP_000483.3:p.Phe508del"
    assert normalized_variant.protein.hgvs_3letter == "p.Phe508del"
    assert normalized_variant.protein.hgvs_1letter == "p.F508del"
    assert normalized_variant.protein.short_name == "F508del"
    assert normalized_variant.protein.civic_profile_name == "CFTR F508del"


def test_non_nc_nm_values_are_not_used() -> None:
    non_nc_nm_record = {
        **CLINGEN_SAMPLE_RECORD,
        "genomicAlleles": [
            {
                "chromosome": "13",
                "coordinates": [
                    {
                        "allele": "C",
                        "end": 28601359,
                        "referenceAllele": "A",
                        "start": 28601358,
                    }
                ],
                "hgvs": ["CM000675.1:g.28601359A>C"],
                "referenceGenome": "GRCh37",
            }
        ],
        "transcriptAlleles": [
            {
                "geneSymbol": "FLT3",
                "geneNCBI_id": 2322,
                "hgvs": ["NM_004119.3:c.2073T>G"],
                "genomeAlignments": [
                    {
                        "referenceGenome": "GRCh37",
                        "chromosome": "13",
                        "start": 28601358,
                        "end": 28601359,
                    }
                ],
                "proteinEffect": {
                    "hgvs": "NP_004110.2:p.Phe691Leu",
                    "hgvsWellDefined": "NP_004110.2:p.Phe691Leu",
                },
                "MANE": {
                    "maneStatus": "MANE Select",
                    "nucleotide": {
                        "RefSeq": {
                            "hgvs": "NR_130706.2:n.2139T>G",
                        }
                    },
                    "protein": {
                        "RefSeq": {
                            "hgvs": "NP_004110.2:p.Phe691Leu",
                        }
                    },
                },
            }
        ],
    }

    original_fetch = variant_normalizer.fetch_allele_registry_record
    try:
        variant_normalizer.fetch_allele_registry_record = lambda submitted_variant: non_nc_nm_record
        normalized_variant = variant_normalizer.normalize_variant("NC_000009.12:g.130714395G>A")
    finally:
        variant_normalizer.fetch_allele_registry_record = original_fetch

    assert normalized_variant.genomic_hgvs.GRCh37 is None
    assert normalized_variant.coordinates.GRCh37 is not None
    assert normalized_variant.coordinates.GRCh37.refseq is None
    assert normalized_variant.transcript_hgvs.mane_select_b38 is None
    assert normalized_variant.transcript_hgvs.canonical_b37 == "NM_004119.3:c.2073T>G"
    assert normalized_variant.transcript_hgvs.representative_transcript_hgvs == "NM_004119.3:c.2073T>G"


def test_representative_transcript_hgvs_falls_back_to_first_nm() -> None:
    transcript_fallback_record = {
        **CLINGEN_SAMPLE_RECORD,
        "transcriptAlleles": [
            {
                "geneSymbol": "FLT3",
                "geneNCBI_id": 2322,
                "hgvs": ["NM_004119.2:c.2073T>G", "NR_130706.2:n.2139T>G"],
                "genomeAlignments": [
                    {
                        "referenceGenome": "GRCh38",
                        "chromosome": "13",
                        "start": 28027221,
                        "end": 28027222,
                    }
                ],
                "proteinEffect": {
                    "hgvs": "NP_004110.2:p.Phe691Leu",
                    "hgvsWellDefined": "NP_004110.2:p.Phe691Leu",
                },
                "MANE": {
                    "maneStatus": "MANE Plus Clinical",
                    "nucleotide": {
                        "RefSeq": {
                            "hgvs": "NR_130706.2:n.2139T>G",
                        }
                    },
                    "protein": {
                        "RefSeq": {
                            "hgvs": "NP_004110.2:p.Phe691Leu",
                        }
                    },
                },
            }
        ],
    }

    original_fetch = variant_normalizer.fetch_allele_registry_record
    try:
        variant_normalizer.fetch_allele_registry_record = lambda submitted_variant: transcript_fallback_record
        normalized_variant = variant_normalizer.normalize_variant("NC_000009.12:g.130714395G>A")
    finally:
        variant_normalizer.fetch_allele_registry_record = original_fetch

    assert normalized_variant.transcript_hgvs.mane_select_b38 is None
    assert normalized_variant.transcript_hgvs.canonical_b37 is None
    assert normalized_variant.transcript_hgvs.representative_transcript_hgvs == "NM_004119.2:c.2073T>G"


def test_vep_query_falls_back_from_grch38_to_mane_select() -> None:
    normalized_variant = variant_normalizer.normalize_variant("NM_004119.3:c.2073T>G")
    attempted_urls: list[str] = []

    class FakeResponse:
        def __init__(self, status_code: int, payload: list[dict]) -> None:
            self.status_code = status_code
            self._payload = payload

        def json(self) -> list[dict]:
            return self._payload

    def fake_httpx_get(url: str, **kwargs) -> FakeResponse:
        attempted_urls.append(url)
        if url.endswith("NC_000013.11%3Ag.28027222A%3EC"):
            return FakeResponse(404, [])
        if url.endswith("NM_004119.3%3Ac.2073T%3EG"):
            return FakeResponse(200, [VEP_SAMPLE_RECORD])
        return FakeResponse(500, [])

    monkeypatch_context = pytest.MonkeyPatch()
    monkeypatch_context.setattr(variant_annotator.httpx, "get", fake_httpx_get)
    try:
        record = REAL_FETCH_VEP_ANNOTATION_RECORD(normalized_variant)
    finally:
        monkeypatch_context.undo()

    assert record == VEP_SAMPLE_RECORD
    assert attempted_urls == [
        "https://rest.ensembl.org/vep/human/hgvs/NC_000013.11%3Ag.28027222A%3EC",
        "https://rest.ensembl.org/vep/human/hgvs/NM_004119.3%3Ac.2073T%3EG",
    ]


def test_annotate_variant_backfills_mane_from_vep_when_clingen_lacks_it() -> None:
    clingen_without_mane_record = {
        **CLINGEN_SAMPLE_RECORD,
        "transcriptAlleles": [
            {
                "geneSymbol": "FLT3",
                "geneNCBI_id": 2322,
                "hgvs": ["NM_004119.2:c.2073T>G", "NR_130706.2:n.2139T>G"],
                "genomeAlignments": [
                    {
                        "referenceGenome": "GRCh38",
                        "chromosome": "13",
                        "start": 28027221,
                        "end": 28027222,
                    }
                ],
                "proteinEffect": {
                    "hgvs": "NP_004110.2:p.Phe691Leu",
                    "hgvsWellDefined": "NP_004110.2:p.Phe691Leu",
                },
                "MANE": {
                    "maneStatus": "MANE Plus Clinical",
                    "nucleotide": {
                        "RefSeq": {
                            "hgvs": "NR_130706.2:n.2139T>G",
                        }
                    },
                    "protein": {
                        "RefSeq": {
                            "hgvs": "NP_004110.2:p.Phe691Leu",
                        }
                    },
                },
            }
        ],
    }

    monkeypatch_context = pytest.MonkeyPatch()
    monkeypatch_context.setattr(
        variant_normalizer,
        "fetch_allele_registry_record",
        lambda submitted_variant: clingen_without_mane_record,
    )
    monkeypatch_context.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: VEP_SAMPLE_RECORD,
    )
    try:
        annotated_variant = variant_annotator.annotate_variant(
            variant_normalizer.normalize_variant("NC_000013.11:g.28027222A>C")
        )
    finally:
        monkeypatch_context.undo()

    assert annotated_variant.normalizedVariant.transcript_hgvs.mane_select_b38 == "NM_004119.3:c.2073T>G"
    assert annotated_variant.normalizedVariant.transcript_hgvs.mane_select_b38_source == "vep"


def test_predict_single_returns_failed_annotation_payload_when_vep_fails() -> None:
    monkeypatch_context = pytest.MonkeyPatch()
    monkeypatch_context.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: (_ for _ in ()).throw(
            variant_annotator.VariantAnnotationError(
                "VEP annotation failed for all supported query forms.",
                [
                    "NC_000013.11:g.28027222A>C",
                    "NM_004119.3:c.2073T>G",
                ],
            )
        ),
    )
    try:
        response = client.get(
            "/predictOncogenicity",
            params={"variant": "NM_004119.3:c.2073T>G"},
        )
    finally:
        monkeypatch_context.undo()

    assert response.status_code == 200
    body = _single_observation(response)
    assert "valueInteger" not in body
    assert body["interpretation"] == []
    assert body["dataAbsentReason"] == {
        "coding": [
            {
                "system": "http://terminology.hl7.org/CodeSystem/data-absent-reason",
                "code": "error",
                "display": "error",
            }
        ],
        "text": "Overall oncogenicity prediction could not be determined because variant annotation failed.",
    }
    assert body["component"] == []


def test_summarize_evidence_reports_prediction_unavailable_when_vep_fails() -> None:
    monkeypatch_context = pytest.MonkeyPatch()
    monkeypatch_context.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: (_ for _ in ()).throw(
            variant_annotator.VariantAnnotationError(
                "VEP annotation failed for all supported query forms.",
                [
                    "NC_000013.11:g.28027222A>C",
                    "NM_004119.3:c.2073T>G",
                ],
                [
                    AnnotationQueryFailure(
                        query="NC_000013.11:g.28027222A>C",
                        cause="HTTP 429 after 4 attempts",
                        httpStatus=429,
                        attempts=4,
                    )
                ],
            )
        ),
    )
    try:
        response = client.get(
            "/summarizeEvidence",
            params={"variant": "NM_004119.3:c.2073T>G"},
        )
    finally:
        monkeypatch_context.undo()

    assert response.status_code == 200
    body = response.json()
    assert body["overallScore"] is None
    assert body["overallClassification"] is None
    assert body["dataAbsentReason"] == "error"
    assert body["predictionStatement"] == (
        "Overall oncogenicity prediction could not be determined because variant annotation failed."
    )
    assert body["annotationError"]["failures"] == [
        {
            "query": "NC_000013.11:g.28027222A>C",
            "cause": "HTTP 429 after 4 attempts",
            "httpStatus": 429,
            "attempts": 4,
        }
    ]


def test_annotate_single_returns_failed_annotation_payload_when_vep_fails() -> None:
    monkeypatch_context = pytest.MonkeyPatch()
    monkeypatch_context.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: (_ for _ in ()).throw(
            variant_annotator.VariantAnnotationError(
                "VEP annotation failed for all supported query forms.",
                [
                    "NC_000013.11:g.28027222A>C",
                    "NM_004119.3:c.2073T>G",
                ],
            )
        ),
    )
    try:
        response = client.get(
            "/annotateVariant",
            params={"variant": "NM_004119.3:c.2073T>G"},
        )
    finally:
        monkeypatch_context.undo()

    assert response.status_code == 200
    body = response.json()
    assert body["normalizedVariant"]["submitted_variant"] == "NM_004119.3:c.2073T>G"
    assert body["annotationStatus"] == "failed"
    assert body["basicAnnotation"] is None
    assert body["computationalAnnotation"] is None


def test_predict_batch_returns_mixed_success_and_failed_annotation_payloads() -> None:
    def fake_fetch_vep_annotation_record(normalized_variant):
        if normalized_variant.submitted_variant == "NC_000013.11:g.28027222A>C":
            raise variant_annotator.VariantAnnotationError(
                "VEP annotation failed for all supported query forms.",
                [
                    "NC_000013.11:g.28027222A>C",
                    "NM_004119.3:c.2073T>G",
                ],
            )
        return VEP_SAMPLE_RECORD

    monkeypatch_context = pytest.MonkeyPatch()
    monkeypatch_context.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        fake_fetch_vep_annotation_record,
    )
    try:
        response = client.post(
            "/predictOncogenicity",
            json={"variants": ["NM_004119.3:c.2073T>G", "NC_000013.11:g.28027222A>C"]},
        )
    finally:
        monkeypatch_context.undo()

    assert response.status_code == 200
    body = response.json()
    first_population = _component_by_code(body["entry"][0]["resource"], "population-evidence")
    assert first_population["valueInteger"] == 1
    assert body["entry"][1]["resource"]["dataAbsentReason"]["coding"][0]["code"] == "error"
    assert body["entry"][1]["resource"]["component"] == []


def test_predict_single_returns_op4_when_population_data_is_missing() -> None:
    no_population_record = {
        **VEP_SAMPLE_RECORD,
        "colocated_variants": [],
    }

    monkeypatch_context = pytest.MonkeyPatch()
    monkeypatch_context.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: no_population_record,
    )
    try:
        response = client.get(
            "/predictOncogenicity",
            params={"variant": "NM_004119.3:c.2073T>G"},
        )
    finally:
        monkeypatch_context.undo()

    assert response.status_code == 200
    body = _single_observation(response)
    assert body["valueInteger"] == 2
    population = _component_by_code(body, "population-evidence")
    assert population["valueInteger"] == 1
    assert population["interpretation"][0]["coding"][0]["code"] == "OP4"
    assert population["interpretation"][0]["text"] == "Absent from gnomAD controls."


def test_predict_single_returns_sbp1_for_low_cadd_and_benign_fathmm_xf() -> None:
    low_cadd_benign_record = {
        **VEP_SAMPLE_RECORD,
        "transcript_consequences": [
            {
                **VEP_SAMPLE_RECORD["transcript_consequences"][0],
                "cadd_phred": 10.4,
                "cadd_raw": 0.42,
                "fathmm-xf_coding_pred": "N",
                "fathmm-xf_coding_score": 0.12,
                "fathmm-xf_coding_rankscore": 0.08,
            },
            VEP_SAMPLE_RECORD["transcript_consequences"][1],
        ],
    }

    monkeypatch_context = pytest.MonkeyPatch()
    monkeypatch_context.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: low_cadd_benign_record,
    )
    try:
        response = client.get(
            "/predictOncogenicity",
            params={"variant": "NM_004119.3:c.2073T>G"},
        )
    finally:
        monkeypatch_context.undo()

    assert response.status_code == 200
    body = _single_observation(response)
    assert body["valueInteger"] == 0
    computational = _component_by_code(body, "computational-evidence")
    assert computational["valueInteger"] == -1
    assert computational["interpretation"][0]["coding"][0]["code"] == "SBP1"


def test_predict_single_applies_op1_for_high_cadd_outside_missense() -> None:
    non_missense_record = {
        **VEP_SAMPLE_RECORD,
        "most_severe_consequence": "synonymous_variant",
        "transcript_consequences": [
            {
                **VEP_SAMPLE_RECORD["transcript_consequences"][0],
                "consequence_terms": ["synonymous_variant"],
                "cadd_phred": 25.3,
                "fathmm-xf_coding_pred": "N",
            },
            VEP_SAMPLE_RECORD["transcript_consequences"][1],
        ],
    }

    monkeypatch_context = pytest.MonkeyPatch()
    monkeypatch_context.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: non_missense_record,
    )
    try:
        response = client.get(
            "/predictOncogenicity",
            params={"variant": "NM_004119.3:c.2073T>G"},
        )
    finally:
        monkeypatch_context.undo()

    assert response.status_code == 200
    body = _single_observation(response)
    assert body["valueInteger"] == 2
    computational = _component_by_code(body, "computational-evidence")
    assert computational["valueInteger"] == 1
    assert computational["interpretation"][0]["coding"][0]["code"] == "OP1"
    assert computational["interpretation"][0]["text"] == (
        "CADD supports oncogenicity for this variant (PHRED 25.3; most severe consequence synonymous_variant)."
    )


def test_predict_single_returns_no_computational_code_for_low_cadd_non_missense() -> None:
    low_cadd_non_missense_record = {
        **VEP_SAMPLE_RECORD,
        "most_severe_consequence": "inframe_deletion",
        "transcript_consequences": [
            {
                **VEP_SAMPLE_RECORD["transcript_consequences"][0],
                "consequence_terms": ["inframe_deletion"],
                "cadd_phred": 10.4,
                "cadd_raw": 0.42,
                "fathmm-xf_coding_pred": "N",
            },
            VEP_SAMPLE_RECORD["transcript_consequences"][1],
        ],
    }

    monkeypatch_context = pytest.MonkeyPatch()
    monkeypatch_context.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: low_cadd_non_missense_record,
    )
    try:
        response = client.get(
            "/predictOncogenicity",
            params={"variant": "NM_004119.3:c.2073T>G"},
        )
    finally:
        monkeypatch_context.undo()

    assert response.status_code == 200
    body = _single_observation(response)
    assert body["valueInteger"] == 3
    assert _component_codes(body) == ["population-evidence", "predictive-evidence"]
    predictive = _component_by_code(body, "predictive-evidence")
    assert predictive["valueInteger"] == 2
    assert predictive["interpretation"][0]["coding"][0]["code"] == "OM2"


def test_predict_single_returns_sbvs1_for_high_population_frequency() -> None:
    high_population_record = {
        **VEP_SAMPLE_RECORD,
        "colocated_variants": [
            {
                "frequencies": {
                    "C": {
                        "gnomade_nfe": 0.054,
                        "gnomade": 0.041,
                        "gnomadg": 0.039,
                    }
                }
            }
        ],
    }

    monkeypatch_context = pytest.MonkeyPatch()
    monkeypatch_context.setattr(
        variant_annotator,
        "fetch_vep_annotation_record",
        lambda normalized_variant: high_population_record,
    )
    try:
        response = client.get(
            "/predictOncogenicity",
            params={"variant": "NM_004119.3:c.2073T>G"},
        )
    finally:
        monkeypatch_context.undo()

    assert response.status_code == 200
    body = _single_observation(response)
    assert body["valueInteger"] == -7
    population = _component_by_code(body, "population-evidence")
    assert population["valueInteger"] == -8
    assert population["interpretation"][0]["coding"][0]["code"] == "SBVS1"


def test_chr_x_and_chr_y_use_numeric_chrom_num() -> None:
    assert variant_normalizer._extract_coordinates(
        {
            "chromosome": "X",
            "coordinates": [{"allele": "A", "end": 32389644, "referenceAllele": "G"}],
        },
        "NC_000023.11:g.32389644G>A",
    ).chrom_num == "23"

    assert variant_normalizer._extract_coordinates(
        {
            "chromosome": "Y",
            "coordinates": [{"allele": "A", "end": 2787423, "referenceAllele": "G"}],
        },
        "NC_000024.10:g.2787423G>A",
    ).chrom_num == "24"

    mitochondrial_coordinates = variant_normalizer._extract_coordinates(
        {
            "chromosome": "MT",
            "coordinates": [{"allele": "G", "end": 3243, "referenceAllele": "A"}],
        },
        "NC_012920.1:g.3243A>G",
    )

    assert mitochondrial_coordinates.chrom == "chrM"
    assert mitochondrial_coordinates.chrom_num == "M"
