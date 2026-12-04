"""Computational evidence scoring for the current rule set.

This module evaluates the lean computational annotations extracted from VEP and
translates them into the internal EvidenceResult shape. OP1 applies when high
CADD or a SpliceAI-predicted splicing effect supports oncogenicity (one OP1,
whichever lines fire). Benign support remains narrower and requires a missense
consequence plus a concordant benign or neutral FATHMM-XF call.
"""

from app.models.annotated_variant import AnnotatedVariant, ComputationalAnnotation
from app.models.prediction import EvidenceResult


OP1_CADD_PHRED_THRESHOLD = 15.0
# ClinGen SVI (Walker et al. 2023): SpliceAI max delta score >= 0.20 supports a splicing effect.
OP1_SPLICEAI_THRESHOLD = 0.20
SBP1_BENIGN_PREDICTIONS = {"N", "neutral", "benign", "tolerated"}


def build_computational_evidence(annotated_variant: AnnotatedVariant) -> EvidenceResult:
    """Score the computational pipeline for one annotated variant.

    Missing upstream annotation becomes not_available rather than a misleading
    score of zero. High CADD or a SpliceAI max delta score >= 0.20 triggers OP1
    across consequence classes (evaluated before SBP1, so a predicted splicing
    effect prevents SBP1). SBP1 remains limited to missense variants because it
    depends on a missense-oriented FATHMM-XF benign or neutral call. Without
    SpliceAI scores, OP1 uses CADD alone.
    """
    if (
        annotated_variant.annotationStatus != "complete"
        or annotated_variant.basicAnnotation is None
        or annotated_variant.computationalAnnotation is None
    ):
        return EvidenceResult(
            score=0,
            evidenceCode=None,
            evidenceStatement="Computational evidence could not be evaluated because annotation data was unavailable.",
            status="not_available",
            source="vep",
            matchedData=None,
            dataAbsentReason="error",
        )

    computational_annotation = annotated_variant.computationalAnnotation
    most_severe_consequence = annotated_variant.basicAnnotation.mostSevereConsequence
    is_missense = most_severe_consequence == "missense_variant"

    cadd_phred = computational_annotation.cadd.phred
    spliceai_max = computational_annotation.spliceAi.maxDeltaScore
    op1_lines = []
    if cadd_phred is not None and cadd_phred >= OP1_CADD_PHRED_THRESHOLD:
        op1_lines.append("CADD")
    if spliceai_max is not None and spliceai_max >= OP1_SPLICEAI_THRESHOLD:
        op1_lines.append("SpliceAI")

    if op1_lines:
        matched_data = _build_matched_data(computational_annotation, most_severe_consequence)
        matched_data["op1Lines"] = op1_lines
        return EvidenceResult(
            score=1,
            evidenceCode="OP1",
            evidenceStatement=_build_op1_statement(op1_lines, cadd_phred, spliceai_max, most_severe_consequence),
            status="applied",
            source="vep",
            matchedData=matched_data,
            dataAbsentReason=None,
        )

    if cadd_phred is None:
        return EvidenceResult(
            score=0,
            evidenceCode=None,
            evidenceStatement="Computational evidence could not be evaluated because CADD annotation was unavailable.",
            status="not_available",
            source="vep",
            matchedData=_build_matched_data(computational_annotation, most_severe_consequence),
            dataAbsentReason="unknown",
        )

    fathmm_prediction = computational_annotation.fathmmXfCoding.prediction
    if is_missense and _is_benign_fathmm_xf_prediction(fathmm_prediction):
        return EvidenceResult(
            score=-1,
            evidenceCode="SBP1",
            evidenceStatement=(
                "Concordant computational predictors support a benign effect for this missense variant "
                f"(CADD PHRED {cadd_phred:.1f}; FATHMM-XF {fathmm_prediction})."
            ),
            status="applied",
            source="vep",
            matchedData=_build_matched_data(computational_annotation, most_severe_consequence),
            dataAbsentReason=None,
        )

    if not is_missense:
        return EvidenceResult(
            score=0,
            evidenceCode=None,
            evidenceStatement=(
                "Computational missense benign rules were not applicable because the most severe consequence "
                f"was {most_severe_consequence or 'unknown'}."
            ),
            status="applied",
            source="vep",
            matchedData=_build_matched_data(computational_annotation, most_severe_consequence),
            dataAbsentReason=None,
        )

    return EvidenceResult(
        score=0,
        evidenceCode=None,
        evidenceStatement="Computational evidence did not meet current scoring criteria.",
        status="applied",
        source="vep",
        matchedData=_build_matched_data(computational_annotation, most_severe_consequence),
        dataAbsentReason=None,
    )


def _build_op1_statement(
    op1_lines: list[str],
    cadd_phred: float | None,
    spliceai_max: float | None,
    most_severe_consequence: str | None,
) -> str:
    consequence = most_severe_consequence or "unknown"
    if op1_lines == ["CADD"]:
        return (
            "CADD supports oncogenicity for this variant "
            f"(PHRED {cadd_phred:.1f}; most severe consequence {consequence})."
        )
    if op1_lines == ["SpliceAI"]:
        cadd_text = f"CADD PHRED {cadd_phred:.1f}" if cadd_phred is not None else "CADD unavailable"
        return (
            "SpliceAI predicts a splicing effect for this variant "
            f"(max delta score {spliceai_max:.2f}; {cadd_text}; most severe consequence {consequence})."
        )
    return (
        "CADD and SpliceAI support oncogenicity for this variant "
        f"(PHRED {cadd_phred:.1f}; SpliceAI max delta score {spliceai_max:.2f}; "
        f"most severe consequence {consequence})."
    )


def _is_benign_fathmm_xf_prediction(prediction: str | None) -> bool:
    """Normalize FATHMM-XF categorical calls to the benign/neutral set used by SBP1."""
    if prediction is None:
        return False
    return prediction.strip().lower() in {value.lower() for value in SBP1_BENIGN_PREDICTIONS}


def _build_matched_data(
    computational_annotation: ComputationalAnnotation,
    most_severe_consequence: str | None,
) -> dict[str, object]:
    """Return the structured computational inputs that drove the scoring decision."""
    return {
        "mostSevereConsequence": most_severe_consequence,
        "caddPhred": computational_annotation.cadd.phred,
        "caddRaw": computational_annotation.cadd.raw,
        "caddSource": computational_annotation.cadd.source,
        "phyloP100wayVertebrate": computational_annotation.phyloP100wayVertebrate,
        "fathmmXfCodingPrediction": computational_annotation.fathmmXfCoding.prediction,
        "fathmmXfCodingScore": computational_annotation.fathmmXfCoding.score,
        "fathmmXfCodingRankscore": computational_annotation.fathmmXfCoding.rankscore,
        "spliceAiMaxDeltaScore": computational_annotation.spliceAi.maxDeltaScore,
    }
