"""ClinMAVE-backed functional evidence scoring.

Two caches are read: ``data/clinmave/``, the retained ClinMAVE panel, and
``data/clinmave_supplement/``, genes ClinMAVE does not yet cover.

Matching, in order (docs/evidence-and-scoring.md, "Current Match Policy"):

1. the exact MANE Select transcript HGVS;
2. for missense variants only, the same amino-acid change on the same transcript
   accession, ignoring version, so a different nucleotide change producing the
   same missense change matches;
3. the GRCh38 coordinate, against the supplement. This is what makes a
   non-coding variant reachable at all - a TERT promoter variant resolves to no
   gene symbol and no MANE coding HGVS, so without it the lane stops before
   matching.

Matched rows are then filtered through ``assay_scope``, which records per
publication what each study's results may be used for. A row recording what a
variant did in a drug-resistance screen is not evidence that it is benign. If
every matched row is excluded the lane returns ``not_available``.

Scoring is by gene role and classification, with one consequence-dependent cell:
a nonsense or frameshift variant in an oncogene with a loss-of-function result
applies SBS2, because a truncated protein cannot be constitutively activating.

Rationale for the scope table, the supplement and that cell is in
``functional-data-design.md`` sections 6.1, 6.2 and 6.4.
"""

from __future__ import annotations

import csv
import gzip
import re
from dataclasses import dataclass
from pathlib import Path

from app.models.annotated_variant import AnnotatedVariant
from app.models.prediction import EvidenceResult
from app.models.tumor_types import TumorType
from app.services.evidence import assay_scope
from app.services.evidence.gene_roles import (
    GENE_ROLE_BOTH,
    GENE_ROLE_ONCOGENE,
    GENE_ROLE_TSG,
    classify_base_gene_role,
    resolve_gene_role,
)


REPO_ROOT = Path(__file__).resolve().parents[3]
CLINMAVE_DATA_DIR = REPO_ROOT / "data" / "clinmave"
# Genes the public ClinMAVE release does not cover, sent to us by the ClinMAVE
# team and rewritten into the export schema by clinmave_supplement_builder. It
# is a separate directory because the downloader deletes anything in
# data/clinmave/ whose gene is not in the ClinMAVE panel, and a supplement gene
# is by definition not in the panel. Both caches are read; if ClinMAVE later
# publishes one of these studies, retire the supplement source file rather than
# carrying the same rows twice.
CLINMAVE_SUPPLEMENT_DATA_DIR = REPO_ROOT / "data" / "clinmave_supplement"

CLASSIFICATION_NORMAL = "Functionally normal"
CLASSIFICATION_GOF = "Gain-of-function"
CLASSIFICATION_LOF = "Loss-of-function"

IDENTIFIER_TRANSCRIPT_HGVS_RE = re.compile(r"^(NM_[0-9]+\.[0-9]+)\([^)]+\):(c\.[^ ]+)")
IDENTIFIER_PROTEIN_RE = re.compile(r"\(p\.([^)]*)\)\s*$")
MISSENSE_PROTEIN_RE = re.compile(r"^p?\.?\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)?$")
NON_MISSENSE_AMINO_ACIDS = {"Ter", "Xaa"}
# A truncating variant cannot produce a constitutively active protein, so a
# loss-of-function result in an oncogene shows no oncogenic effect. Restricted to
# these two: a missense loss-of-function is a measurement of reduced activity,
# which is weaker ground for asserting no oncogenic effect. See
# functional-data-design.md section 6.4.
NULL_CONSEQUENCES = {"stop_gained", "frameshift_variant"}
MATCH_TYPE_EXACT = "exact"
MATCH_TYPE_PROTEIN = "protein"
MATCH_TYPE_GENOMIC = "genomic"


@dataclass(slots=True)
class ClinMaveRow:
    identifier: str
    transcript_hgvs: str
    gene: str
    functional_classification: str
    functional_description: str
    molecular_consequence: str
    phenotype: str
    dataset_id: str
    score: str
    publication: str


@dataclass(slots=True)
class ClinMaveGeneIndex:
    by_transcript_hgvs: dict[str, list[ClinMaveRow]]
    # (transcript accession without version, three-letter missense change e.g. "Arg175His")
    by_protein_change: dict[tuple[str, str], list[ClinMaveRow]]


_GENE_INDEX_CACHE: dict[str, ClinMaveGeneIndex] = {}

# (chrom e.g. "chr5", 1-based position, ref, alt) -> rows, built over the
# supplement only. The supplement is small and is where non-coding rows live; the
# main cache is 731k coding rows that the transcript key already reaches.
_GENOMIC_INDEX_CACHE: dict[tuple[str, int, str, str], list[ClinMaveRow]] | None = None


def build_functional_evidence(
    annotated_variant: AnnotatedVariant,
    tumor_type: TumorType | None = None,
) -> EvidenceResult:
    if annotated_variant.annotationStatus != "complete":
        return _build_not_available_result(
            statement="Functional evidence could not be evaluated because annotation data was unavailable.",
            matched_data=None,
            absent_reason="error",
        )

    normalized_variant = annotated_variant.normalizedVariant
    gene = (normalized_variant.geneSymbol or "").upper()
    mane_select_b38 = normalized_variant.transcript_hgvs.mane_select_b38

    # Genomic fallback, tried wherever the transcript key cannot reach a row.
    # A promoter variant resolves to no gene symbol and no MANE coding HGVS, so
    # without this the lane stops before it ever looks anything up.
    genomic_rows = _genomic_match(normalized_variant)
    genomic_hgvs_b38 = normalized_variant.genomic_hgvs.GRCh38

    if not gene:
        if genomic_rows is None:
            return _build_not_available_result(
                statement="Functional evidence not available: no gene symbol was resolved for this variant.",
                matched_data={"tumorType": tumor_type},
            )
        gene = genomic_rows[0].gene

    if not mane_select_b38 and genomic_rows is None:
        return _build_not_available_result(
            statement=(
                "Functional evidence not available: no MANE transcript HGVS "
                f"representation was resolved for gene {gene}."
            ),
            matched_data={"gene": gene, "tumorType": tumor_type},
        )

    gene_index = _get_gene_index(gene)
    if gene_index is None and genomic_rows is None:
        return _build_not_available_result(
            statement=(
                "Functional evidence not available: gene "
                f"{gene} is not included in the retained ClinMAVE dataset."
            ),
            matched_data={
                "gene": gene,
                "tumorType": tumor_type,
                "maneSelectB38": mane_select_b38,
            },
        )

    match_type = MATCH_TYPE_EXACT
    matched_rows = None
    protein_key = None
    if gene_index is not None and mane_select_b38:
        matched_rows = gene_index.by_transcript_hgvs.get(mane_select_b38)
        protein_key = _protein_match_key(annotated_variant, mane_select_b38)
        if matched_rows is None and protein_key is not None:
            matched_rows = gene_index.by_protein_change.get(protein_key)
            match_type = MATCH_TYPE_PROTEIN
    if matched_rows is None and genomic_rows is not None:
        matched_rows = genomic_rows
        match_type = MATCH_TYPE_GENOMIC
    if matched_rows is None:
        return _build_not_available_result(
            statement=(
                "Functional evidence not available: this variant was not found "
                f"in the retained ClinMAVE dataset for gene {gene}."
            ),
            matched_data={
                "gene": gene,
                "tumorType": tumor_type,
                "maneSelectB38": mane_select_b38,
                "proteinChangeChecked": f"p.{protein_key[1]}" if protein_key else None,
            },
        )
    if match_type == MATCH_TYPE_EXACT:
        matched_on = mane_select_b38
    elif match_type == MATCH_TYPE_PROTEIN:
        matched_on = f"protein change p.{protein_key[1]}"
    else:
        matched_on = genomic_hgvs_b38 or "GRCh38 coordinates"

    all_matched_rows = matched_rows
    matched_rows, out_of_scope_rows = _apply_assay_scope(matched_rows)
    if not matched_rows:
        phenotypes = sorted({row.phenotype for row in out_of_scope_rows if row.phenotype})
        return _build_not_available_result(
            statement=(
                "Functional evidence not available: every ClinMAVE result for "
                f"gene {gene} and {matched_on} comes from an assay whose readout "
                "does not support an oncogenicity call in that direction"
                + (f" ({'; '.join(phenotypes)})" if phenotypes else "")
                + "."
            ),
            matched_data=_build_matched_data(
                all_matched_rows,
                gene,
                tumor_type,
                None,
                match_type,
                mane_select_b38,
                out_of_scope_rows=out_of_scope_rows,
            ),
        )

    classifications = {
        row.functional_classification
        for row in matched_rows
        if row.functional_classification
    }
    if len(classifications) != 1:
        return EvidenceResult(
            score=0,
            evidenceCode=None,
            evidenceStatement=(
                "ClinMAVE contains conflicting functional classifications for "
                f"gene {gene} and {matched_on}; no functional "
                "evidence rule is applied."
            ),
            status="applied",
            source="clinmave",
            matchedData=_build_matched_data(
                matched_rows, gene, tumor_type, None, match_type, mane_select_b38,
                out_of_scope_rows=out_of_scope_rows,
            ),
        )

    matched_row = matched_rows[-1]
    resolved_role = resolve_gene_role(gene, tumor_type)
    if resolved_role is None:
        if classify_base_gene_role(gene) == GENE_ROLE_BOTH:
            if tumor_type is None:
                statement = (
                    "Functional evidence not available: gene "
                    f"{gene} requires tumor type to resolve functional interpretation."
                )
            else:
                statement = (
                    "Functional evidence not available: no ClinMAVE role "
                    f"mapping is defined for gene {gene} in tumor type {tumor_type}."
                )
        else:
            statement = (
                "Functional evidence not available: no supported gene role "
                f"mapping is defined for gene {gene}."
            )
        return _build_not_available_result(
            statement=statement,
            matched_data=_build_matched_data(
                matched_rows,
                gene,
                tumor_type,
                resolved_role,
                match_type,
                mane_select_b38,
                out_of_scope_rows=out_of_scope_rows,
            ),
        )

    classification = matched_row.functional_classification
    matched_data = _build_matched_data(
        matched_rows, gene, tumor_type, resolved_role, match_type, mane_select_b38,
        out_of_scope_rows=out_of_scope_rows,
    )

    if resolved_role == GENE_ROLE_ONCOGENE and classification == CLASSIFICATION_GOF:
        return EvidenceResult(
            score=4,
            evidenceCode="OS2",
            evidenceStatement=(
                f"ClinMAVE shows gain-of-function for this variant in oncogene {gene}."
            ),
            status="applied",
            source="clinmave",
            matchedData=matched_data,
        )

    if resolved_role == GENE_ROLE_TSG and classification == CLASSIFICATION_LOF:
        return EvidenceResult(
            score=4,
            evidenceCode="OS2",
            evidenceStatement=(
                f"ClinMAVE shows loss-of-function for this variant in tumor suppressor gene {gene}."
            ),
            status="applied",
            source="clinmave",
            matchedData=matched_data,
        )

    if resolved_role == GENE_ROLE_ONCOGENE and classification == CLASSIFICATION_NORMAL:
        return EvidenceResult(
            score=-4,
            evidenceCode="SBS2",
            evidenceStatement=(
                f"ClinMAVE shows functionally normal activity for this variant in oncogene {gene}."
            ),
            status="applied",
            source="clinmave",
            matchedData=matched_data,
        )

    if resolved_role == GENE_ROLE_TSG and classification == CLASSIFICATION_NORMAL:
        return EvidenceResult(
            score=-4,
            evidenceCode="SBS2",
            evidenceStatement=(
                "ClinMAVE shows functionally normal activity for this "
                f"variant in tumor suppressor gene {gene}."
            ),
            status="applied",
            source="clinmave",
            matchedData=matched_data,
        )

    if resolved_role == GENE_ROLE_ONCOGENE and classification == CLASSIFICATION_LOF:
        consequence = _most_severe_consequence(annotated_variant)
        if consequence in NULL_CONSEQUENCES:
            return EvidenceResult(
                score=-4,
                evidenceCode="SBS2",
                evidenceStatement=(
                    f"ClinMAVE shows loss-of-function for this {consequence.replace('_', ' ')} "
                    f"in oncogene {gene}; a truncated protein cannot be constitutively "
                    "activating, so the variant shows no oncogenic effect."
                ),
                status="applied",
                source="clinmave",
                matchedData=matched_data,
            )
        return EvidenceResult(
            score=0,
            evidenceCode=None,
            evidenceStatement=(
                "ClinMAVE shows loss-of-function for this variant in oncogene "
                f"{gene}; no functional evidence rule is applied."
            ),
            status="applied",
            source="clinmave",
            matchedData=matched_data,
        )

    if resolved_role == GENE_ROLE_TSG and classification == CLASSIFICATION_GOF:
        return EvidenceResult(
            score=0,
            evidenceCode=None,
            evidenceStatement=(
                "ClinMAVE shows gain-of-function for this variant in tumor "
                f"suppressor gene {gene}; no functional evidence rule is applied."
            ),
            status="applied",
            source="clinmave",
            matchedData=matched_data,
        )

    return _build_not_available_result(
        statement=(
            "Functional evidence not available: ClinMAVE classification "
            f"{classification!r} is not supported for gene {gene}."
        ),
        matched_data=matched_data,
    )


def _build_not_available_result(
    statement: str,
    matched_data: dict[str, str | None] | None,
    absent_reason: str = "unsupported",
) -> EvidenceResult:
    return EvidenceResult(
        score=0,
        evidenceCode=None,
        evidenceStatement=statement,
        status="not_available",
        source="clinmave",
        matchedData=matched_data,
        dataAbsentReason=absent_reason,
    )


def _apply_assay_scope(
    matched_rows: list[ClinMaveRow],
) -> tuple[list[ClinMaveRow], list[ClinMaveRow]]:
    """Split matched rows into those the scope table admits and those it excludes.

    A row is excluded when its publication (optionally narrowed by gene and
    phenotype) is recorded in ``data/clinmave_assay_scope.csv`` as not supporting
    an oncogenicity call in that row's direction. A publication absent from the
    table admits everything. See ``assay_scope`` for the resolution rules.
    """
    admitted: list[ClinMaveRow] = []
    excluded: list[ClinMaveRow] = []
    for row in matched_rows:
        if assay_scope.admits(
            row.publication, row.gene, row.phenotype, row.functional_classification
        ):
            admitted.append(row)
        else:
            excluded.append(row)
    return admitted, excluded


def _build_matched_data(
    matched_rows: list[ClinMaveRow],
    gene: str,
    tumor_type: TumorType | None,
    resolved_role: str | None,
    match_type: str,
    mane_select_b38: str,
    out_of_scope_rows: list[ClinMaveRow] | None = None,
) -> dict[str, object]:
    matched_row = matched_rows[-1]
    out_of_scope_rows = out_of_scope_rows or []
    return {
        "gene": gene,
        "tumorType": tumor_type,
        "resolvedGeneRole": resolved_role,
        "matchType": match_type,
        "clinmaveIdentifier": matched_row.identifier,
        "matchingClinmaveIdentifiers": [row.identifier for row in matched_rows],
        "maneSelectB38": mane_select_b38,
        "clinmaveTranscriptHgvs": matched_row.transcript_hgvs,
        "functionalClassification": matched_row.functional_classification,
        "functionalDescription": matched_row.functional_description,
        "molecularConsequence": matched_row.molecular_consequence,
        "phenotype": matched_row.phenotype,
        "datasetId": matched_row.dataset_id,
        "score": matched_row.score,
        "publication": matched_row.publication,
        "matchingRowCount": len(matched_rows),
        "matchingDatasetIds": [row.dataset_id for row in matched_rows],
        "matchingFunctionalClassifications": [
            row.functional_classification for row in matched_rows
        ],
        "assayScopeExcludedRowCount": len(out_of_scope_rows),
        "assayScopeExcludedPhenotypes": sorted(
            {row.phenotype for row in out_of_scope_rows if row.phenotype}
        ),
        "assayScopeExcludedPublications": sorted(
            {row.publication for row in out_of_scope_rows if row.publication}
        ),
    }


def _most_severe_consequence(annotated_variant: AnnotatedVariant) -> str | None:
    basic = annotated_variant.basicAnnotation
    return basic.mostSevereConsequence if basic is not None else None


def _protein_match_key(annotated_variant: AnnotatedVariant, mane_select_b38: str) -> tuple[str, str] | None:
    """Key for the protein-level fallback, or None if the variant is not a missense substitution."""
    basic = annotated_variant.basicAnnotation
    if basic is None or basic.mostSevereConsequence != "missense_variant":
        return None
    change = _parse_missense_change(annotated_variant.normalizedVariant.protein.hgvs_3letter)
    if change is None:
        return None
    return (_transcript_accession(mane_select_b38), change)


def _parse_missense_change(protein_hgvs: str | None) -> str | None:
    """Return e.g. "Arg175His" for a missense substitution, else None."""
    if not protein_hgvs:
        return None
    match = MISSENSE_PROTEIN_RE.match(protein_hgvs.split(":")[-1].strip())
    if match is None:
        return None
    ref, position, alt = match.groups()
    if ref == alt or ref in NON_MISSENSE_AMINO_ACIDS or alt in NON_MISSENSE_AMINO_ACIDS:
        return None
    return f"{ref}{position}{alt}"


def _transcript_accession(transcript_hgvs: str) -> str:
    return transcript_hgvs.split(":", 1)[0].split(".", 1)[0]


def _index_file(
    path: Path,
    gene: str,
    rows_by_transcript_hgvs: dict[str, list[ClinMaveRow]],
    rows_by_protein_change: dict[tuple[str, str], list[ClinMaveRow]],
) -> None:
    """Add one gzipped per-gene export's rows to the two in-memory indexes."""
    with gzip.open(path, mode="rt", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        identifier_column = (reader.fieldnames or ["Identifier"])[0]
        for row in reader:
            identifier = (row.get(identifier_column) or "").strip()
            transcript_hgvs = _normalize_identifier_to_transcript_hgvs(identifier)
            if transcript_hgvs is None:
                continue
            clinmave_row = ClinMaveRow(
                identifier=identifier,
                transcript_hgvs=transcript_hgvs,
                gene=(row.get("Gene name") or gene).strip().upper(),
                functional_classification=(
                    row.get("Functional classification") or ""
                ).strip(),
                functional_description=(
                    row.get("Functional description") or ""
                ).strip(),
                molecular_consequence=(
                    row.get("Molecular consequence") or ""
                ).strip(),
                phenotype=(row.get("Phenotype") or "").strip(),
                dataset_id=(row.get("Dataset ID") or "").strip(),
                score=(row.get("Score") or "").strip(),
                publication=(row.get("Publication") or "").strip(),
            )
            rows_by_transcript_hgvs.setdefault(transcript_hgvs, []).append(clinmave_row)
            protein_match = IDENTIFIER_PROTEIN_RE.search(identifier)
            missense_change = _parse_missense_change(protein_match.group(1)) if protein_match else None
            if missense_change is not None:
                key = (_transcript_accession(transcript_hgvs), missense_change)
                rows_by_protein_change.setdefault(key, []).append(clinmave_row)


def _get_genomic_index() -> dict[tuple[str, int, str, str], list[ClinMaveRow]]:
    """Index the supplement by GRCh38 coordinate, so non-coding rows are reachable.

    The transcript key cannot reach a variant that resolves to no MANE coding
    HGVS - a TERT promoter variant, for one. The supplement carries Chrom,
    Position and Ref/Alt for every row, so a coordinate key costs nothing to
    build. It is deliberately limited to the supplement: the main cache is
    coding, 731k rows, and already reachable by transcript.
    """
    global _GENOMIC_INDEX_CACHE
    if _GENOMIC_INDEX_CACHE is not None:
        return _GENOMIC_INDEX_CACHE

    index: dict[tuple[str, int, str, str], list[ClinMaveRow]] = {}
    if CLINMAVE_SUPPLEMENT_DATA_DIR.is_dir():
        for path in sorted(CLINMAVE_SUPPLEMENT_DATA_DIR.glob("variants.*.csv.gz")):
            gene = path.name.removeprefix("variants.").removesuffix(".csv.gz").upper()
            with gzip.open(path, mode="rt", newline="", encoding="utf-8-sig") as handle:
                reader = csv.DictReader(handle)
                identifier_column = (reader.fieldnames or ["Identifier"])[0]
                for row in reader:
                    key = _genomic_key(
                        row.get("Chrom"), row.get("Position"), row.get("Ref/Alt")
                    )
                    if key is None:
                        continue
                    identifier = (row.get(identifier_column) or "").strip()
                    index.setdefault(key, []).append(
                        ClinMaveRow(
                            identifier=identifier,
                            transcript_hgvs=_normalize_identifier_to_transcript_hgvs(identifier) or "",
                            gene=(row.get("Gene name") or gene).strip().upper(),
                            functional_classification=(row.get("Functional classification") or "").strip(),
                            functional_description=(row.get("Functional description") or "").strip(),
                            molecular_consequence=(row.get("Molecular consequence") or "").strip(),
                            phenotype=(row.get("Phenotype") or "").strip(),
                            dataset_id=(row.get("Dataset ID") or "").strip(),
                            score=(row.get("Score") or "").strip(),
                            publication=(row.get("Publication") or "").strip(),
                        )
                    )
    _GENOMIC_INDEX_CACHE = index
    return index


def _genomic_key(
    chrom: str | None, position: str | None, ref_alt: str | None
) -> tuple[str, int, str, str] | None:
    """Normalize a row's coordinate columns into the index key, or None if unusable."""
    chrom = (chrom or "").strip()
    position = (position or "").strip()
    ref_alt = (ref_alt or "").strip()
    if not chrom or not position or "/" not in ref_alt:
        return None
    if not chrom.startswith("chr"):
        chrom = f"chr{chrom}"
    ref, _, alt = ref_alt.partition("/")
    if not ref or not alt:
        return None
    try:
        return (chrom, int(position), ref.upper(), alt.upper())
    except ValueError:
        return None


def _genomic_match(normalized_variant) -> list[ClinMaveRow] | None:
    """Supplement rows at this variant's GRCh38 coordinate, or None."""
    coordinates = normalized_variant.coordinates.GRCh38
    if coordinates is None:
        return None
    key = _genomic_key(
        coordinates.chrom, str(coordinates.pos) if coordinates.pos is not None else None,
        f"{coordinates.ref or ''}/{coordinates.alt or ''}",
    )
    if key is None:
        return None
    return _get_genomic_index().get(key)


def _get_gene_index(gene: str) -> ClinMaveGeneIndex | None:
    """Index a gene's rows from the main cache and the supplement, or None if neither has it."""
    gene = gene.upper()
    cached = _GENE_INDEX_CACHE.get(gene)
    if cached is not None:
        return cached

    paths = [
        directory / f"variants.{gene}.csv.gz"
        for directory in (CLINMAVE_DATA_DIR, CLINMAVE_SUPPLEMENT_DATA_DIR)
    ]
    paths = [path for path in paths if path.exists()]
    if not paths:
        return None

    rows_by_transcript_hgvs: dict[str, list[ClinMaveRow]] = {}
    rows_by_protein_change: dict[tuple[str, str], list[ClinMaveRow]] = {}
    for path in paths:
        _index_file(path, gene, rows_by_transcript_hgvs, rows_by_protein_change)

    index = ClinMaveGeneIndex(
        by_transcript_hgvs=rows_by_transcript_hgvs,
        by_protein_change=rows_by_protein_change,
    )
    _GENE_INDEX_CACHE[gene] = index
    return index


def _normalize_identifier_to_transcript_hgvs(identifier: str) -> str | None:
    match = IDENTIFIER_TRANSCRIPT_HGVS_RE.match(identifier)
    if match is None:
        return None
    return f"{match.group(1)}:{match.group(2)}"
