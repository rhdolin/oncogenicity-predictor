"""HTTP route definitions for annotation, evidence summary, and prediction.

This module keeps transport concerns thin: request parsing, response models,
and translation of normalization failures into HTTP errors. Domain workflow is
deferred to orchestration services so the pipeline logic stays testable.
"""

from fastapi import APIRouter, HTTPException, Query

from app.models.annotated_variant import AnnotatedVariant
from app.models.prediction import (
    OncogenicityObservation,
    OncogenicityObservationBundle,
    OncogenicityPredictionSummary,
)
from app.models.requests import VCF_ROW_COLUMNS, BatchRequest, GenomeBuild, SVBatchRequest
from app.models.tumor_types import TumorType
from app.services.fhir import build_oncogenicity_observation_bundle
from app.services.sv_oncogenicity import (
    GenomicsServerError,
    StructuralVariant,
    VcfRowError,
    build_sv_observation,
    parse_vcf_row,
    predict_structural_variant,
)
from app.services.normalization.variant_normalizer import VariantNormalizationError
from app.services.orchestration.single_variant_pipeline import (
    run_single_variant_annotation_pipeline,
    run_single_variant_evidence_summary_pipeline,
    run_single_variant_pipeline,
)


router = APIRouter()


def _annotate_variant_or_raise(submitted_variant: str) -> AnnotatedVariant:
    """Run the annotation pipeline and translate normalization failures into HTTP 400 errors."""
    try:
        return run_single_variant_annotation_pipeline(submitted_variant)
    except VariantNormalizationError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


def _predict_variant_or_raise(
    submitted_variant: str,
    tumor_type: TumorType | None = None,
) -> OncogenicityObservation:
    """Run the FHIR prediction pipeline and translate normalization failures into HTTP 400 errors."""
    try:
        return run_single_variant_pipeline(submitted_variant, tumor_type=tumor_type)
    except VariantNormalizationError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


def _summarize_variant_or_raise(
    submitted_variant: str,
    tumor_type: TumorType | None = None,
) -> OncogenicityPredictionSummary:
    """Run the internal evidence-summary pipeline and translate normalization failures into HTTP 400 errors."""
    try:
        return run_single_variant_evidence_summary_pipeline(
            submitted_variant,
            tumor_type=tumor_type,
        )
    except VariantNormalizationError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.get(
    "/predictOncogenicity",
    tags=["Public Interfaces"],
    response_model=OncogenicityObservationBundle,
    response_model_exclude_none=True,
    summary="Predict oncogenicity for a single variant",
    description=(
        "Accepts one submitted variant in HGVS or SPDI format, normalizes it through the "
        "ClinGen Allele Registry, annotates it through Ensembl VEP, evaluates "
        "the currently implemented evidence pipelines, and returns a FHIR Bundle "
        "holding one Observation-style prediction object with `issued`, a custom "
        "extension carrying the submitted variant (plus a `tumor-type` extension "
        "when `tumorType` is supplied), a `method` whose `coding[0].version` gives "
        "the algorithm version, an overall score, a final "
        "classification when available, and score-contributing evidence components. "
        "If no evidence lanes are evaluable, the Observation is returned with "
        "a top-level data-absent reason instead. Also accepts an optional "
        "`tumorType` query parameter used by context-dependent evidence rules."
    ),
)
def predict_single(
    variant: str = Query(
        description=(
            "Variant for which to predict oncogenicity. Must be provided in "
            "HGVS or SPDI format on an NC_ or NM_ reference sequence."
        ),
        example="NM_001002295.2:c.3G>A",
    ),
    tumorType: TumorType | None = Query(
        default=None,
        description="Optional tumor type used for context-dependent evidence rules.",
        example="Non-Small Cell Lung Cancer",
    ),
) -> OncogenicityObservationBundle:
    """Handle GET requests for a single clinician-facing FHIR prediction, returned in a Bundle."""
    return build_oncogenicity_observation_bundle([_predict_variant_or_raise(variant, tumor_type=tumorType)])


@router.get(
    "/annotateVariant",
    tags=["Internal Interfaces"],
    response_model=AnnotatedVariant,
    summary="Annotate a single variant",
    description=(
        "Accepts one submitted variant in HGVS or SPDI format, normalizes it through the "
        "ClinGen Allele Registry, annotates it through Ensembl VEP, and returns "
        "the internal AnnotatedVariant JSON shape. If annotation fails, the "
        "response still returns NormalizedVariant data plus annotation failure "
        "metadata, including the failure cause for each VEP query form. VEP calls "
        "are retried on timeouts, network errors, 429, and 5xx responses."
    ),
)
def annotate_single(
    variant: str = Query(
        description=(
            "Variant to annotate. Must be provided in "
            "HGVS or SPDI format on an NC_ or NM_ reference sequence."
        ),
        example="NM_001002295.2:c.3G>A",
    ),
) -> AnnotatedVariant:
    """Handle GET requests for the internal annotation payload."""
    return _annotate_variant_or_raise(variant)


@router.get(
    "/summarizeEvidence",
    tags=["Internal Interfaces"],
    response_model=OncogenicityPredictionSummary,
    summary="Summarize evidence for a single variant",
    description=(
        "Internal/debug endpoint. Accepts one submitted variant in HGVS or SPDI format, "
        "normalizes it through the ClinGen Allele Registry, annotates it through "
        "Ensembl VEP, evaluates the currently implemented evidence pipelines, "
        "and returns the raw evidence summary JSON before FHIR Observation mapping. "
        "If no evidence lanes are evaluable, the summary exposes a top-level "
        "data-absent reason and no final score or classification; if VEP annotation "
        "failed, `annotationError` gives the cause for each query form. "
        "Also accepts an optional `tumorType` query parameter used by context-dependent evidence rules; "
        "the summary echoes it, together with the `algorithmVersion` that produced the result."
    ),
)
def summarize_single(
    variant: str = Query(
        description=(
            "Variant to summarize. Must be provided in "
            "HGVS or SPDI format on an NC_ or NM_ reference sequence."
        ),
        example="NM_001002295.2:c.3G>A",
    ),
    tumorType: TumorType | None = Query(
        default=None,
        description="Optional tumor type used for context-dependent evidence rules.",
        example="Non-Small Cell Lung Cancer",
    ),
) -> OncogenicityPredictionSummary:
    """Handle GET requests for the raw evidence summary before FHIR mapping."""
    return _summarize_variant_or_raise(variant, tumor_type=tumorType)


@router.post(
    "/predictOncogenicity",
    tags=["Public Interfaces"],
    response_model=OncogenicityObservationBundle,
    response_model_exclude_none=True,
    summary="Predict oncogenicity for a batch of variants",
    description=(
        "Accepts a list of submitted variants in HGVS or SPDI format, normalizes each one "
        "through ClinGen, annotates each one through Ensembl VEP, evaluates the "
        "currently implemented evidence pipelines, and returns a FHIR Bundle "
        "containing one Observation-style prediction resource per input variant. Variants with annotation "
        "failures are returned in-band rather than failing the whole batch, but "
        "the clinician-facing FHIR component list remains compact and may "
        "therefore be empty for those variants, with a top-level data-absent "
        "reason when the overall prediction is unavailable. The request body "
        "also accepts an optional top-level `tumorType` field applied to each batch entry "
        "and echoed on each Observation as a `tumor-type` extension."
    ),
)
def predict_batch(request: BatchRequest) -> OncogenicityObservationBundle:
    """Handle batch prediction requests by running the single-variant pipeline per input."""
    observations = [
        _predict_variant_or_raise(variant, tumor_type=request.tumorType)
        for variant in request.variants
    ]
    return build_oncogenicity_observation_bundle(observations)


SV_DESCRIPTION_COMMON = (
    "Classifies a structural variant's effect on each gene it touches as Possibly oncogenic or VUS, "
    "with the reason. The rules are this project's own, built from published pieces, and not validated. "
    "Each VCF row is pasted unchanged: exactly the 8 fixed columns (CHROM POS ID REF ALT QUAL FILTER INFO), "
    "separated by tabs or spaces, with copy number in INFO/CN. FORMAT and sample columns, breakend (BND) "
    "rows and chrM are refused. The whole request is validated before any work; anything invalid returns "
    "HTTP 400 naming the problem. Returns a FHIR Bundle with one Observation per SV and gene, each echoing "
    "its row as submitted."
)


def _parse_vcf_rows_or_raise(rows: list[str]) -> list[tuple[str, StructuralVariant]]:
    """Validate every row before any work; one invalid row fails the request, listing every invalid row."""
    variants: list[tuple[str, StructuralVariant]] = []
    problems: list[str] = []
    for number, row in enumerate(rows, start=1):
        try:
            variants.append((row, parse_vcf_row(row)))
        except VcfRowError as exc:
            problems.append(f"VCF row {number} {exc}" if len(rows) > 1 else f"The VCF row {exc}")
    if problems:
        raise HTTPException(status_code=400, detail="; ".join(problems))
    return variants


def _predict_svs_or_raise(
    variants: list[tuple[str, StructuralVariant]],
    build: GenomeBuild,
    tumor_type: TumorType | None,
) -> OncogenicityObservationBundle:
    observations = []
    try:
        for row, variant in variants:
            for result in predict_structural_variant(variant, build, tumor_type):
                observations.append(build_sv_observation(result, row, build, tumor_type))
    except GenomicsServerError as exc:
        raise HTTPException(status_code=502, detail=f"Genomics server unavailable: {exc}") from exc
    return build_oncogenicity_observation_bundle(observations)


@router.get(
    "/predictSVOncogenicity",
    tags=["Public Interfaces"],
    response_model=OncogenicityObservationBundle,
    response_model_exclude_none=True,
    summary="Predict oncogenicity for one structural variant",
    description=SV_DESCRIPTION_COMMON,
)
def predict_sv_single(
    build: GenomeBuild = Query(description="Genome build of the VCF row.", example="GRCh38"),
    vcf: str = Query(
        description="One VCF row. " + VCF_ROW_COLUMNS,
        # A named example: Swagger would render a plain `example` as HTML, reading <DEL> as a tag.
        openapi_examples={
            "deletion": {
                "summary": "APC deletion",
                "value": "chr5 112700000 . T <DEL> . PASS SVTYPE=DEL;END=112850000;CN=0",
            }
        },
    ),
    tumorType: TumorType | None = Query(
        default=None,
        description="Optional tumor type; needed for the amplification rule.",
        example="Colorectal Cancer",
    ),
) -> OncogenicityObservationBundle:
    """Handle GET requests for one SV."""
    variants = _parse_vcf_rows_or_raise([vcf])
    return _predict_svs_or_raise(variants, build, tumorType)


@router.post(
    "/predictSVOncogenicity",
    tags=["Public Interfaces"],
    response_model=OncogenicityObservationBundle,
    response_model_exclude_none=True,
    summary="Predict oncogenicity for several structural variants",
    description=SV_DESCRIPTION_COMMON + " `build` and `tumorType` are given once per request.",
)
def predict_sv_batch(request: SVBatchRequest) -> OncogenicityObservationBundle:
    """Handle POST requests for several SVs."""
    variants = _parse_vcf_rows_or_raise(request.vcf)
    return _predict_svs_or_raise(variants, request.build, request.tumorType)
