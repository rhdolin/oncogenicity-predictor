"""Predictive evidence scoring for oncogenicity rules.

The predictive pipeline combines local gene-role heuristics with ClinVar-backed
protein-change matching. ClinVar searches are fielded by gene and variant name,
but because Entrez fielded searches are not exact string lookups, returned
summaries are filtered locally against exact protein aliases.
"""

import os
import re
import time

import httpx

from app.models.annotated_variant import AnnotatedVariant
from app.models.prediction import EvidenceResult
from app.models.tumor_types import TumorType
from app.services.annotation.variant_annotator import AMINO_ACID_THREE_TO_ONE
from app.services.evidence.civic_assertions import find_om4_assertions, find_os1_assertions
from app.services.evidence.gene_roles import (
    GENE_ROLE_BOTH,
    GENE_ROLE_ONCOGENE,
    GENE_ROLE_TSG,
    classify_base_gene_role,
    resolve_gene_role,
)


CLINVAR_ESEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
CLINVAR_ESUMMARY_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
NCBI_TOOL = "oncogenicity-predictor"
NCBI_RETRYABLE_STATUS_CODES = {429, 500, 502, 503, 504}
NULL_VARIANT_TERMS = {
    "transcript_ablation",
    "frameshift_variant",
    "splice_donor_variant",
    "splice_acceptor_variant",
    "start_lost",
    "stop_gained",
}
LENGTH_CHANGE_TERMS = {
    "inframe_insertion",
    "inframe_deletion",
}

OVS1_SCORE = 8
OS1_SCORE = 4
OM2_SCORE = 2
OM4_SCORE = 2
SBP2_SCORE = -1
SBP2_PHYLOP_THRESHOLD = 2.0
# ClinGen SVI (Walker et al. 2023): SpliceAI max delta score <= 0.10 supports no splicing impact.
SBP2_SPLICEAI_THRESHOLD = 0.10
_last_ncbi_request_started_at = 0.0


class ClinVarLookupError(Exception):
    """Raised when ClinVar cannot be queried or returns an unusable payload."""


def _get_ncbi_min_request_interval_seconds() -> float:
    configured_interval = os.getenv("NCBI_MIN_REQUEST_INTERVAL_SECONDS")
    if configured_interval is not None:
        return max(float(configured_interval), 0.0)
    return 0.1 if os.getenv("NCBI_API_KEY") else 0.34


def _get_ncbi_max_retries() -> int:
    configured_retries = os.getenv("NCBI_MAX_RETRIES")
    if configured_retries is not None:
        return max(int(configured_retries), 0)
    return 2


def _get_ncbi_retry_delay_seconds() -> float:
    configured_delay = os.getenv("NCBI_RETRY_DELAY_SECONDS")
    if configured_delay is not None:
        return max(float(configured_delay), 0.0)
    return 1.0


def _pace_ncbi_request() -> None:
    global _last_ncbi_request_started_at

    min_interval_seconds = _get_ncbi_min_request_interval_seconds()
    if min_interval_seconds <= 0:
        _last_ncbi_request_started_at = time.monotonic()
        return

    now = time.monotonic()
    elapsed = now - _last_ncbi_request_started_at
    if elapsed < min_interval_seconds:
        time.sleep(min_interval_seconds - elapsed)
        now = time.monotonic()

    _last_ncbi_request_started_at = now


def _get_retry_delay_seconds(response: httpx.Response | None, attempt: int) -> float:
    if response is not None:
        retry_after_header = response.headers.get("Retry-After")
        if retry_after_header is not None:
            try:
                return max(float(retry_after_header), 0.0)
            except ValueError:
                pass

    base_delay = _get_ncbi_retry_delay_seconds()
    return base_delay * (attempt + 1)


def _get_ncbi_json(url: str, params: dict[str, str | int]) -> dict:
    max_retries = _get_ncbi_max_retries()

    for attempt in range(max_retries + 1):
        _pace_ncbi_request()
        try:
            response = httpx.get(url, params=params, timeout=30.0)
            response.raise_for_status()
            payload = response.json()
        except httpx.HTTPStatusError as exc:
            status_code = exc.response.status_code
            if status_code in NCBI_RETRYABLE_STATUS_CODES and attempt < max_retries:
                time.sleep(_get_retry_delay_seconds(exc.response, attempt))
                continue
            raise ClinVarLookupError("ClinVar request failed.") from exc
        except httpx.HTTPError as exc:
            if attempt < max_retries:
                time.sleep(_get_retry_delay_seconds(response=None, attempt=attempt))
                continue
            raise ClinVarLookupError("ClinVar request failed.") from exc

        if not isinstance(payload, dict):
            raise ClinVarLookupError("ClinVar returned an unexpected payload.")
        return payload

    raise ClinVarLookupError("ClinVar request failed.")


def build_predictive_evidence(
    annotated_variant: AnnotatedVariant,
    tumor_type: TumorType | None = None,
) -> EvidenceResult:
    """Evaluate the currently implemented predictive evidence rule set."""
    if (
        annotated_variant.annotationStatus != "complete"
        or annotated_variant.basicAnnotation is None
        or annotated_variant.computationalAnnotation is None
    ):
        return _not_available_result(
            "Predictive evidence could not be evaluated because annotation data was unavailable.",
            matched_data=None,
            reason="error",
        )

    normalized_variant = annotated_variant.normalizedVariant
    consequence = annotated_variant.basicAnnotation.mostSevereConsequence
    phylo_p = annotated_variant.computationalAnnotation.phyloP100wayVertebrate
    spliceai_max = annotated_variant.computationalAnnotation.spliceAi.maxDeltaScore
    gene = normalized_variant.geneSymbol
    gene_role = classify_base_gene_role(gene)
    resolved_gene_role = resolve_gene_role(gene, tumor_type)
    one_letter_change = normalized_variant.protein.short_name
    three_letter_change = _extract_three_letter_protein_token(
        normalized_variant.protein.hgvs_3letter
    )
    one_letter_residue = _extract_one_letter_residue_token(one_letter_change)
    three_letter_residue = _extract_three_letter_residue_token(
        normalized_variant.protein.hgvs_3letter
    )

    matched_data = {
        "implementedRules": ["OVS1", "OS1", "OM2", "SBP2", "OM4"],
        "gene": gene,
        "geneRole": gene_role,
        "resolvedGeneRole": resolved_gene_role,
        "tumorType": tumor_type,
        "mostSevereConsequence": consequence,
        "phyloP100wayVertebrate": phylo_p,
        "spliceAiMaxDeltaScore": spliceai_max,
        "proteinChangeOneLetter": one_letter_change,
        "proteinChangeThreeLetter": three_letter_change,
        "residueTokenOneLetter": one_letter_residue,
        "residueTokenThreeLetter": three_letter_residue,
        "attemptedQueries": [],
    }
    blockers: list[tuple[str, str]] = []

    if consequence in NULL_VARIANT_TERMS:
        if not gene:
            blockers.append(
                (
                    (
                        "Predictive OVS1 evidence could not be evaluated because the normalized "
                        "gene symbol was unavailable."
                    ),
                    "unknown",
                )
            )
        elif gene_role == GENE_ROLE_BOTH and resolved_gene_role is None:
            # Dual-role policy (docs/v2-design.md 5.1): loss of function is the
            # tumor suppressor mechanism, so a null variant in an oncogene-and-TSG
            # gene counts toward OVS1 without a tumor type. A supplied tumor type
            # that explicitly maps the gene to oncogene still takes precedence
            # (resolved_gene_role == oncogene, which does not reach this branch).
            matched_data["ovs1RoleBasis"] = "dual_role_policy"
            return EvidenceResult(
                score=OVS1_SCORE,
                evidenceCode="OVS1",
                evidenceStatement=(
                    f"{consequence} variant in {gene}, a gene with both oncogene and tumor suppressor roles; "
                    "loss of function acts through its tumor suppressor role."
                ),
                status="applied",
                source="predictive",
                matchedData=matched_data,
                dataAbsentReason=None,
            )
        elif resolved_gene_role == GENE_ROLE_TSG:
            return EvidenceResult(
                score=OVS1_SCORE,
                evidenceCode="OVS1",
                evidenceStatement=(
                    f"{consequence} variant in known tumor suppressor gene {gene}."
                ),
                status="applied",
                source="predictive",
                matchedData=matched_data,
                dataAbsentReason=None,
            )

    if _has_queryable_protein_change(one_letter_change):
        if not gene:
            blockers.append(
                (
                    (
                        "Predictive OS1 evidence could not be evaluated because the normalized "
                        "gene symbol was unavailable."
                    ),
                    "unknown",
                )
            )
        else:
            os1_result = _evaluate_os1(
                gene,
                one_letter_change,
                three_letter_change,
                matched_data,
                caid=normalized_variant.identifiers.caid,
            )
            if os1_result is not None:
                return os1_result
            if matched_data.get("os1LookupFailed"):
                blockers.append(
                    (
                        "Predictive OS1 evidence could not be evaluated because the ClinVar lookup failed.",
                        "error",
                    )
                )

    if consequence in LENGTH_CHANGE_TERMS or consequence == "stop_lost":
        if not gene:
            blockers.append(
                (
                    (
                        "Predictive OM2 evidence could not be evaluated because the normalized "
                        "gene symbol was unavailable."
                    ),
                    "unknown",
                )
            )
        elif _matches_om2(consequence, gene_role, resolved_gene_role):
            return EvidenceResult(
                score=OM2_SCORE,
                evidenceCode="OM2",
                evidenceStatement=_build_om2_statement(
                    consequence,
                    gene,
                    gene_role,
                    resolved_gene_role,
                ),
                status="applied",
                source="predictive",
                matchedData=matched_data,
                dataAbsentReason=None,
            )

    if consequence == "synonymous_variant":
        if phylo_p is None:
            blockers.append(
                (
                    "Predictive SBP2 evidence could not be evaluated because phyloP annotation was unavailable.",
                    "unknown",
                )
            )
        elif phylo_p < SBP2_PHYLOP_THRESHOLD:
            # Horak SBP2 also requires that splicing predictors show no impact.
            # Without SpliceAI scores, fall back to the conservation-only check.
            if spliceai_max is None:
                matched_data["sbp2SplicingCheck"] = "spliceai_unavailable"
                statement = (
                    f"Synonymous variant with low conservation scores in {gene or 'unknown gene'} "
                    "(SpliceAI unavailable; splicing impact not assessed)."
                )
            elif spliceai_max <= SBP2_SPLICEAI_THRESHOLD:
                matched_data["sbp2SplicingCheck"] = "no_predicted_impact"
                statement = (
                    f"Synonymous variant with low conservation scores and no predicted splicing impact "
                    f"in {gene or 'unknown gene'} (SpliceAI max delta score {spliceai_max:.2f})."
                )
            else:
                matched_data["sbp2SplicingCheck"] = "predicted_impact"
                statement = None
            if statement is not None:
                return EvidenceResult(
                    score=SBP2_SCORE,
                    evidenceCode="SBP2",
                    evidenceStatement=statement,
                    status="applied",
                    source="predictive",
                    matchedData=matched_data,
                    dataAbsentReason=None,
                )

    if consequence == "missense_variant":
        if not gene or not one_letter_residue:
            blockers.append(
                (
                    (
                        "Predictive OM4 evidence could not be evaluated because the normalized "
                        "residue token was unavailable."
                    ),
                    "unknown",
                )
            )
        else:
            om4_result = _evaluate_om4(
                gene,
                one_letter_change,
                one_letter_residue,
                three_letter_residue,
                matched_data,
            )
            if om4_result is not None:
                return om4_result
            if matched_data.get("om4LookupFailed"):
                blockers.append(
                    (
                        "Predictive OM4 evidence could not be evaluated because the ClinVar lookup failed.",
                        "error",
                    )
                )

    if blockers:
        statement, reason = blockers[0]
        return _not_available_result(statement, matched_data=matched_data, reason=reason)

    return EvidenceResult(
        score=0,
        evidenceCode=None,
        evidenceStatement=(
            "Predictive evidence did not meet current scoring criteria."
        ),
        status="applied",
        source="predictive",
        matchedData=matched_data,
        dataAbsentReason=None,
    )


def _evaluate_os1(
    gene: str,
    one_letter_change: str,
    three_letter_change: str | None,
    matched_data: dict,
    caid: str | None = None,
) -> EvidenceResult | None:
    """OS1 if ClinVar or a CIViC oncogenicity assertion establishes the same amino-acid change."""
    queries = _build_os1_queries(gene, one_letter_change, three_letter_change)
    matched_data["os1Queries"] = queries
    matched_data["attemptedQueries"].extend(queries)

    clinvar_match = None
    try:
        clinvar_ids, successful_query = _search_first_matching_query(queries)
        matched_data["os1SuccessfulQuery"] = successful_query
        matched_data["os1CandidateVariationIds"] = clinvar_ids
        if clinvar_ids:
            clinvar_match = _find_os1_match(fetch_clinvar_summaries(clinvar_ids), one_letter_change)
    except ClinVarLookupError:
        matched_data["os1LookupFailed"] = True

    civic_matches = find_os1_assertions(gene, one_letter_change, caid)
    if clinvar_match is None and not civic_matches:
        return None

    _record_established_by(matched_data, "OS1", clinvar_match, civic_matches)
    if civic_matches:
        matched_data.pop("os1LookupFailed", None)
    return EvidenceResult(
        score=OS1_SCORE,
        evidenceCode="OS1",
        evidenceStatement=_build_established_statement("OS1", clinvar_match, civic_matches),
        status="applied",
        source="predictive",
        matchedData=matched_data,
        dataAbsentReason=None,
    )


def _evaluate_om4(
    gene: str,
    one_letter_change: str | None,
    one_letter_residue: str,
    three_letter_residue: str | None,
    matched_data: dict,
) -> EvidenceResult | None:
    """OM4 if ClinVar or a CIViC assertion establishes a different missense change at the residue."""
    queries = _build_om4_queries(gene, one_letter_residue, three_letter_residue)
    matched_data["om4Queries"] = queries
    matched_data["attemptedQueries"].extend(queries)

    clinvar_match = None
    try:
        clinvar_ids, successful_query = _search_first_matching_query(queries)
        matched_data["om4SuccessfulQuery"] = successful_query
        matched_data["om4CandidateVariationIds"] = clinvar_ids
        if clinvar_ids:
            clinvar_match = _find_om4_match(fetch_clinvar_summaries(clinvar_ids), one_letter_change)
    except ClinVarLookupError:
        matched_data["om4LookupFailed"] = True

    civic_matches = find_om4_assertions(gene, one_letter_change)
    if clinvar_match is None and not civic_matches:
        return None

    _record_established_by(matched_data, "OM4", clinvar_match, civic_matches)
    if civic_matches:
        matched_data.pop("om4LookupFailed", None)
    return EvidenceResult(
        score=OM4_SCORE,
        evidenceCode="OM4",
        evidenceStatement=_build_established_statement("OM4", clinvar_match, civic_matches),
        status="applied",
        source="predictive",
        matchedData=matched_data,
        dataAbsentReason=None,
    )


def _record_established_by(
    matched_data: dict,
    rule: str,
    clinvar_match: dict | None,
    civic_matches: list[dict[str, str]],
) -> None:
    established_by = []
    if clinvar_match is not None:
        established_by.append("ClinVar")
        matched_data.update(
            {
                "matchedVariationId": clinvar_match["uid"],
                "matchedProteinAliases": clinvar_match["proteinAliases"],
                "matchedProteinChange": clinvar_match["proteinChange"],
                "matchedOncogenicityClassification": clinvar_match["oncogenicityClassification"],
                "matchedTitle": clinvar_match["title"],
            }
        )
    if civic_matches:
        established_by.append("CIViC")
        matched_data["civicAssertions"] = civic_matches
    matched_data["establishedBy"] = established_by
    matched_data["matchedRule"] = rule


def _build_established_statement(
    rule: str,
    clinvar_match: dict | None,
    civic_matches: list[dict[str, str]],
) -> str:
    """Evidence statement naming the source(s); ClinVar-only wording is unchanged from v1."""
    civic_text = "; ".join(f"{item['assertionId']}, {item['status']}" for item in civic_matches)
    if rule == "OS1":
        if not civic_matches:
            return "Same amino acid change as a previously established somatic oncogenic ClinVar variant."
        if clinvar_match is None:
            return (
                "Same amino acid change as a variant established as oncogenic by a CIViC "
                f"oncogenicity assertion ({civic_text})."
            )
        return (
            "Same amino acid change as a previously established somatic oncogenic ClinVar variant, "
            f"also established as oncogenic by a CIViC oncogenicity assertion ({civic_text})."
        )
    if not civic_matches:
        return (
            "Missense variant at an amino acid residue where a different "
            "somatic oncogenic missense variant is established in ClinVar."
        )
    if clinvar_match is None:
        return (
            "Missense variant at an amino acid residue where a different missense variant is established "
            f"as oncogenic by a CIViC oncogenicity assertion ({civic_text})."
        )
    return (
        "Missense variant at an amino acid residue where a different missense variant is established "
        f"as oncogenic in ClinVar and by a CIViC oncogenicity assertion ({civic_text})."
    )


def search_clinvar_variation_ids(query: str, retmax: int = 100) -> list[str]:
    """Return ClinVar variation IDs for a fielded ESearch query."""
    params = {
        "db": "clinvar",
        "term": query,
        "retmode": "json",
        "retmax": retmax,
        "tool": NCBI_TOOL,
    }
    email = os.getenv("NCBI_EMAIL")
    api_key = os.getenv("NCBI_API_KEY")
    if email:
        params["email"] = email
    if api_key:
        params["api_key"] = api_key

    payload = _get_ncbi_json(CLINVAR_ESEARCH_URL, params)
    results = payload.get("esearchresult", {})
    id_list = results.get("idlist")
    if not isinstance(id_list, list):
        raise ClinVarLookupError("ClinVar ESearch returned an unexpected payload.")
    return [str(uid) for uid in id_list]


def fetch_clinvar_summaries(variation_ids: list[str]) -> dict[str, dict]:
    """Fetch ClinVar ESummary documents keyed by variation ID."""
    if not variation_ids:
        return {}

    params = {
        "db": "clinvar",
        "id": ",".join(variation_ids),
        "retmode": "json",
        "tool": NCBI_TOOL,
    }
    email = os.getenv("NCBI_EMAIL")
    api_key = os.getenv("NCBI_API_KEY")
    if email:
        params["email"] = email
    if api_key:
        params["api_key"] = api_key

    payload = _get_ncbi_json(CLINVAR_ESUMMARY_URL, params)
    result = payload.get("result")
    if not isinstance(result, dict):
        raise ClinVarLookupError("ClinVar ESummary returned an unexpected payload.")
    return {
        str(uid): summary
        for uid, summary in result.items()
        if uid != "uids" and isinstance(summary, dict)
    }


def _build_os1_queries(
    gene: str,
    one_letter_change: str,
    three_letter_change: str | None,
) -> list[str]:
    queries = [f"{gene}[gene] AND {one_letter_change}[varnam]"]
    if three_letter_change and three_letter_change != one_letter_change:
        queries.append(f"{gene}[gene] AND {three_letter_change}[varnam]")
    return queries


def _build_om4_queries(
    gene: str,
    one_letter_residue: str,
    three_letter_residue: str | None,
) -> list[str]:
    queries = [f"{gene}[gene] AND {one_letter_residue}[varnam]"]
    if three_letter_residue and three_letter_residue != one_letter_residue:
        queries.append(f"{gene}[gene] AND {three_letter_residue}[varnam]")
    return queries


def _search_first_matching_query(queries: list[str]) -> tuple[list[str], str | None]:
    for query in queries:
        ids = search_clinvar_variation_ids(query)
        if ids:
            return ids, query
    return [], None


def _extract_three_letter_protein_token(hgvs_3letter: str | None) -> str | None:
    if not hgvs_3letter:
        return None
    return hgvs_3letter.removeprefix("p.") or None


def _extract_one_letter_residue_token(one_letter_change: str | None) -> str | None:
    parsed_change = _parse_one_letter_substitution(one_letter_change)
    if parsed_change is None:
        return None
    return f"{parsed_change['ref']}{parsed_change['position']}"


def _extract_three_letter_residue_token(hgvs_3letter: str | None) -> str | None:
    if not hgvs_3letter:
        return None
    match = re.match(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter)$", hgvs_3letter)
    if not match:
        return None
    return f"{match.group(1)}{match.group(2)}"


TITLE_PROTEIN_CHANGE_RE = re.compile(r"\(p\.([^()]+)\)\s*$")
THREE_LETTER_AMINO_ACID_RE = re.compile(r"[A-Z][a-z]{2}")


def _title_protein_change(title: object) -> str | None:
    """One-letter protein change from a ClinVar title, e.g. "...(p.Glu339Ter)" -> "E339*", "(p.Glu110del)" -> "E110del".

    ClinVar titles name the record's preferred transcript (normally MANE Select),
    so this is comparable with our MANE protein change. The ``protein_change``
    field is not used for matching: it lists aliases from every isoform, so a
    residue number there can refer to a different position on another isoform.
    """
    if not isinstance(title, str):
        return None
    match = TITLE_PROTEIN_CHANGE_RE.search(title)
    if not match:
        return None
    change = match.group(1)
    unknown = [code for code in THREE_LETTER_AMINO_ACID_RE.findall(change) if code not in AMINO_ACID_THREE_TO_ONE]
    if unknown:
        return None
    return THREE_LETTER_AMINO_ACID_RE.sub(lambda m: AMINO_ACID_THREE_TO_ONE[m.group(0)], change)


def _find_os1_match(summaries: dict[str, dict], query_change: str) -> dict | None:
    """Same amino-acid change, compared on the ClinVar record's own (title) protein change."""
    for uid, summary in summaries.items():
        oncogenicity = _extract_oncogenicity_description(summary)
        if not _is_supported_somatic_oncogenicity(oncogenicity):
            continue

        title_change = _title_protein_change(summary.get("title"))
        if title_change != query_change:
            continue

        return {
            "uid": uid,
            "oncogenicityClassification": oncogenicity,
            "proteinAliases": _extract_protein_aliases(summary.get("protein_change")),
            "proteinChange": title_change,
            "title": summary.get("title"),
        }

    return None


def _find_om4_match(summaries: dict[str, dict], query_change: str | None) -> dict | None:
    """A different missense change at the same residue (Horak OM4), on the record's title protein change."""
    query_substitution = _parse_one_letter_substitution(query_change)
    if query_substitution is None:
        return None

    for uid, summary in summaries.items():
        oncogenicity = _extract_oncogenicity_description(summary)
        if not _is_supported_somatic_oncogenicity(oncogenicity):
            continue

        title_change = _title_protein_change(summary.get("title"))
        candidate_substitution = _parse_one_letter_substitution(title_change)
        if candidate_substitution is None or candidate_substitution["alt"] in {"*", "="}:
            continue
        if (
            candidate_substitution["ref"] == query_substitution["ref"]
            and candidate_substitution["position"] == query_substitution["position"]
            and candidate_substitution["alt"] != query_substitution["alt"]
        ):
            return {
                "uid": uid,
                "oncogenicityClassification": oncogenicity,
                "proteinAliases": _extract_protein_aliases(summary.get("protein_change")),
                "proteinChange": title_change,
                "title": summary.get("title"),
            }

    return None


def _extract_oncogenicity_description(summary: dict) -> str:
    oncogenicity = summary.get("oncogenicity_classification") or {}
    if not isinstance(oncogenicity, dict):
        return ""
    description = oncogenicity.get("description")
    return description.strip().lower() if isinstance(description, str) else ""


def _is_supported_somatic_oncogenicity(description: str) -> bool:
    return description in {"oncogenic", "likely oncogenic", "oncogenic/likely oncogenic"}


def _extract_protein_aliases(protein_change: object) -> list[str]:
    if not isinstance(protein_change, str):
        return []
    aliases = []
    for token in protein_change.split(","):
        alias = token.strip()
        if alias and alias not in aliases:
            aliases.append(alias)
    return aliases


def _has_queryable_protein_change(one_letter_change: str | None) -> bool:
    if not one_letter_change:
        return False
    return one_letter_change not in {"=", "?"}


def _parse_one_letter_substitution(one_letter_change: str | None) -> dict[str, str] | None:
    if not one_letter_change:
        return None
    match = re.match(r"^([A-Z*])(\d+)([A-Z*])$", one_letter_change)
    if not match:
        return None
    return {
        "ref": match.group(1),
        "position": match.group(2),
        "alt": match.group(3),
    }


def _matches_om2(
    consequence: str | None,
    gene_role: str | None,
    resolved_gene_role: str | None,
) -> bool:
    if consequence in LENGTH_CHANGE_TERMS:
        return gene_role in {GENE_ROLE_ONCOGENE, GENE_ROLE_TSG, GENE_ROLE_BOTH}
    if consequence == "stop_lost":
        if gene_role == GENE_ROLE_BOTH and resolved_gene_role is None:
            return False
        return resolved_gene_role == GENE_ROLE_TSG
    return False


def _build_om2_statement(
    consequence: str | None,
    gene: str,
    gene_role: str | None,
    resolved_gene_role: str | None,
) -> str:
    if consequence == "stop_lost":
        return f"stop_lost variant in known tumor suppressor gene {gene}."
    if gene_role in {GENE_ROLE_ONCOGENE, GENE_ROLE_BOTH}:
        return f"{consequence} variant in known cancer gene {gene}."
    if resolved_gene_role == GENE_ROLE_TSG:
        return f"{consequence} variant in known tumor suppressor gene {gene}."
    return f"{consequence} variant in known tumor suppressor gene {gene}."


def _not_available_result(
    statement: str,
    matched_data: dict | None,
    reason: str,
) -> EvidenceResult:
    return EvidenceResult(
        score=0,
        evidenceCode=None,
        evidenceStatement=statement,
        status="not_available",
        source="predictive",
        matchedData=matched_data,
        dataAbsentReason=reason,
    )
