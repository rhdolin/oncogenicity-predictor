from typing import Literal

from pydantic import BaseModel, Field

from app.models.normalized_variant import NormalizedVariant


class PopulationSummary(BaseModel):
    maxSubpopulationAf: float | None = None
    maxSubpopulationLabel: str | None = None
    maxOverallAf: float | None = None
    maxOverallLabel: str | None = None


class TranscriptConsequence(BaseModel):
    transcriptRefSeq: str
    consequenceTerms: list[str] = Field(default_factory=list)
    proteinStart: int | None = None
    proteinEnd: int | None = None
    aminoAcids: str | None = None
    proteinHgvs: str | None = None
    proteinEventType: Literal[
        "substitution",
        "deletion",
        "insertion",
        "duplication",
        "delins",
        "frameshift",
        "extension",
        "stop_gain",
        "stop_loss",
        "silent",
        "unknown",
    ] | None = None
    rawProteinHgvs: str | None = None
    isManeSelect: bool | None = None


class BasicAnnotation(BaseModel):
    mostSevereConsequence: str | None = None
    transcriptConsequences: list[TranscriptConsequence] = Field(default_factory=list)
    population: PopulationSummary = Field(default_factory=PopulationSummary)


class CaddAnnotation(BaseModel):
    phred: float | None = None
    raw: float | None = None
    # "cadd_plugin": Ensembl VEP CADD plugin (genome-wide CADD files) in the main request;
    # "cadd_plugin_dedicated_request": the same plugin, from a separate CADD-only request.
    source: str | None = None


class SpliceAiAnnotation(BaseModel):
    """SpliceAI delta scores (0-1) from Ensembl VEP: acceptor/donor gain and loss."""

    dsAg: float | None = None
    dsAl: float | None = None
    dsDg: float | None = None
    dsDl: float | None = None
    maxDeltaScore: float | None = None


class FathmmXfCodingAnnotation(BaseModel):
    prediction: str | None = None
    score: float | None = None
    rankscore: float | None = None


class ComputationalAnnotation(BaseModel):
    cadd: CaddAnnotation = Field(default_factory=CaddAnnotation)
    phyloP100wayVertebrate: float | None = None
    fathmmXfCoding: FathmmXfCodingAnnotation = Field(default_factory=FathmmXfCodingAnnotation)
    spliceAi: SpliceAiAnnotation = Field(default_factory=SpliceAiAnnotation)


class AnnotationQueryFailure(BaseModel):
    """Why one VEP query form failed, after any retries."""

    query: str
    cause: str
    httpStatus: int | None = None
    attempts: int = 1


class AnnotationError(BaseModel):
    source: str
    message: str
    attemptedQueries: list[str] = Field(default_factory=list)
    failures: list[AnnotationQueryFailure] = Field(default_factory=list)


class AnnotatedVariant(BaseModel):
    normalizedVariant: NormalizedVariant
    annotationStatus: Literal["complete", "failed"]
    annotationError: AnnotationError | None = None
    basicAnnotation: BasicAnnotation | None = None
    computationalAnnotation: ComputationalAnnotation | None = None


class AnnotatedVariantBatchResponse(BaseModel):
    annotated_variants: list[AnnotatedVariant]
