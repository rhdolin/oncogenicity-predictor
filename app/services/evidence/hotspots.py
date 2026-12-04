"""Cancer Hotspots evidence scoring.

This module loads the bundled Cancer Hotspots workbook into an in-memory index
on first use and applies the current hotspot rule set against transcript-level
protein consequences. SNVs require exact gene, position, and amino-acid change
agreement. Indels are supported only when the transcript consequence can be
compared directly to the workbook's native event representation.

Two v2 supplements (docs/v2-design.md sections 5.4 and 5.7):

- ``data/hotspots_supplement.csv``: patient counts per residue and per
  single-residue protein change from public cBioPortal cohorts, including
  hematologic cancers. For SNVs, the residue count and the protein-change count
  are each the higher of Cancer Hotspots and the supplement (not the sum), and
  the unchanged OS3/OM3/OP3 thresholds are then applied. The supplement only
  keeps changes seen in >= 10 patients, so it can supply OM3/OS3 but never OP3.
- ``data/noncoding_hotspots.csv``: recurrent non-coding variants (TERT
  promoter), matched on the normalized GRCh38 genomic HGVS. Checked before the
  gene-symbol requirement, since promoter variants normalize without a gene.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
import re
from zipfile import ZipFile
import xml.etree.ElementTree as ET

from app.models.annotated_variant import AnnotatedVariant, TranscriptConsequence
from app.models.prediction import EvidenceResult


DATA_DIR = Path(__file__).resolve().parents[3] / "data"
WORKBOOK_PATH = DATA_DIR / "hotspots_v2.xlsx"
SUPPLEMENT_PATH = DATA_DIR / "hotspots_supplement.csv"
NONCODING_PATH = DATA_DIR / "noncoding_hotspots.csv"
SOURCE_CANCER_HOTSPOTS = "Cancer Hotspots"
SOURCE_SUPPLEMENT = "cBioPortal supplement"
SOURCE_NONCODING = "non-coding hotspot table"
OS3_RESIDUE_THRESHOLD = 50
SAME_CHANGE_THRESHOLD = 10
XML_NS = {"a": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
INDIRECT_EVENT_TYPES = {"deletion", "insertion", "duplication", "delins"}


class HotspotDataError(Exception):
    """Raised when the local hotspot workbook cannot be parsed into a usable index."""


@dataclass(frozen=True)
class SnpHotspotRecord:
    gene: str
    position: int
    ref_amino_acid: str
    alt_amino_acid: str
    mutation_count: int
    variant_count: int


@dataclass(frozen=True)
class IndelHotspotRecord:
    gene: str
    hotspot_position: str
    event: str
    event_start: int | None
    event_end: int | None
    mutation_count: int
    variant_count: int


@dataclass(frozen=True)
class HotspotIndex:
    snv_by_gene: dict[str, tuple[SnpHotspotRecord, ...]]
    indel_by_gene: dict[str, tuple[IndelHotspotRecord, ...]]


@dataclass(frozen=True)
class SupplementIndex:
    # (gene, change e.g. "D835Y") -> patients with that change
    change_patients: dict[tuple[str, str], int]
    # (gene, residue e.g. "D835") -> patients with any qualifying change at the residue
    residue_patients: dict[tuple[str, str], int]


@dataclass(frozen=True)
class NonCodingHotspotRecord:
    gene: str
    region: str
    genomic_hgvs_grch38: str
    transcript_hgvs: str
    common_name: str
    position_total_samples: int
    same_change_samples: int
    source: str


EMPTY_SUPPLEMENT_INDEX = SupplementIndex(change_patients={}, residue_patients={})


def build_hotspots_evidence(annotated_variant: AnnotatedVariant) -> EvidenceResult:
    """Score Cancer Hotspots evidence for one annotated variant."""
    if annotated_variant.annotationStatus != "complete" or annotated_variant.basicAnnotation is None:
        return EvidenceResult(
            score=0,
            evidenceCode=None,
            evidenceStatement="Hotspots evidence could not be evaluated because annotation data was unavailable.",
            status="not_available",
            source="cancerhotspots",
            matchedData=None,
            dataAbsentReason="error",
        )

    gene_symbol = annotated_variant.normalizedVariant.geneSymbol
    transcript_consequences = annotated_variant.basicAnnotation.transcriptConsequences

    noncoding_match = _match_noncoding_hotspot(annotated_variant.normalizedVariant.genomic_hgvs.GRCh38)
    if noncoding_match is not None:
        return noncoding_match

    if not gene_symbol:
        return EvidenceResult(
            score=0,
            evidenceCode=None,
            evidenceStatement=(
                "Hotspots evidence could not be evaluated because the normalized "
                "gene symbol was unavailable."
            ),
            status="not_available",
            source="cancerhotspots",
            matchedData=None,
            dataAbsentReason="unknown",
        )

    try:
        hotspot_index = _get_hotspot_index()
    except (FileNotFoundError, HotspotDataError) as exc:
        return EvidenceResult(
            score=0,
            evidenceCode=None,
            evidenceStatement=(
                "Hotspots evidence could not be evaluated because the local Cancer Hotspots data "
                f"was unavailable or unreadable: {exc}"
            ),
            status="not_available",
            source="cancerhotspots",
            matchedData={"gene": gene_symbol},
            dataAbsentReason="error",
        )

    for consequence in transcript_consequences:
        matched_record = _match_transcript_consequence(gene_symbol, consequence, hotspot_index)
        if matched_record is not None:
            return matched_record

    return EvidenceResult(
        score=0,
        evidenceCode=None,
        evidenceStatement="Hotspots evidence did not meet current scoring criteria.",
        status="applied",
        source="cancerhotspots",
        matchedData={
            "gene": gene_symbol,
            "evaluatedTranscriptCount": len(transcript_consequences),
        },
        dataAbsentReason=None,
    )


@lru_cache(maxsize=1)
def _get_supplement_index() -> SupplementIndex:
    if not SUPPLEMENT_PATH.exists():
        return EMPTY_SUPPLEMENT_INDEX
    change_patients: dict[tuple[str, str], int] = {}
    residue_patients: dict[tuple[str, str], int] = {}
    with SUPPLEMENT_PATH.open(newline="", encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle):
            gene = (row.get("gene") or "").strip()
            change = (row.get("protein_change") or "").strip()
            residue = (row.get("residue") or "").strip()
            change_count = _parse_int(row.get("change_patients"))
            residue_count = _parse_int(row.get("residue_patients"))
            if not gene or not change or not residue or change_count is None or residue_count is None:
                continue
            change_patients[(gene, change)] = change_count
            residue_patients[(gene, residue)] = max(residue_count, residue_patients.get((gene, residue), 0))
    return SupplementIndex(change_patients=change_patients, residue_patients=residue_patients)


@lru_cache(maxsize=1)
def _get_noncoding_index() -> dict[str, NonCodingHotspotRecord]:
    """Non-coding hotspot rows keyed by GRCh38 genomic HGVS (e.g. ``NC_000005.10:g.1295113G>A``)."""
    if not NONCODING_PATH.exists():
        return {}
    records: dict[str, NonCodingHotspotRecord] = {}
    with NONCODING_PATH.open(newline="", encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle):
            hgvs = _grch38_genomic_hgvs(row.get("grch38_chrom"), row.get("grch38_pos"), row.get("ref"), row.get("alt"))
            total = _parse_int(row.get("position_total_samples"))
            same = _parse_int(row.get("same_change_samples"))
            if hgvs is None or total is None or same is None:
                continue
            records[hgvs] = NonCodingHotspotRecord(
                gene=(row.get("gene") or "").strip(),
                region=(row.get("region") or "").strip(),
                genomic_hgvs_grch38=hgvs,
                transcript_hgvs=(row.get("transcript_hgvs") or "").strip(),
                common_name=(row.get("common_name") or "").strip(),
                position_total_samples=total,
                same_change_samples=same,
                source=(row.get("source") or "").strip(),
            )
    return records


GRCH38_CHROMOSOME_ACCESSIONS = {
    **{str(number): f"NC_{number:06d}" for number in range(1, 23)},
    "X": "NC_000023",
    "Y": "NC_000024",
}
GRCH38_ACCESSION_VERSIONS = {
    "NC_000001": 11, "NC_000002": 12, "NC_000003": 12, "NC_000004": 12, "NC_000005": 10,
    "NC_000006": 12, "NC_000007": 14, "NC_000008": 11, "NC_000009": 12, "NC_000010": 11,
    "NC_000011": 10, "NC_000012": 12, "NC_000013": 11, "NC_000014": 9, "NC_000015": 10,
    "NC_000016": 10, "NC_000017": 11, "NC_000018": 10, "NC_000019": 10, "NC_000020": 11,
    "NC_000021": 9, "NC_000022": 11, "NC_000023": 11, "NC_000024": 10,
}


def _grch38_genomic_hgvs(chrom: str | None, pos: str | None, ref: str | None, alt: str | None) -> str | None:
    """HGVS for a substitution or same-length delins, in ClinGen's normalized form."""
    chrom_key = (chrom or "").strip().removeprefix("chr")
    accession = GRCH38_CHROMOSOME_ACCESSIONS.get(chrom_key)
    start = _parse_int(pos)
    ref = (ref or "").strip().upper()
    alt = (alt or "").strip().upper()
    if accession is None or start is None or not ref or not alt or len(ref) != len(alt):
        return None
    prefix = f"{accession}.{GRCH38_ACCESSION_VERSIONS[accession]}:g."
    if len(ref) == 1:
        return f"{prefix}{start}{ref}>{alt}"
    return f"{prefix}{start}_{start + len(ref) - 1}delins{alt}"


def _match_noncoding_hotspot(genomic_hgvs_grch38: str | None) -> EvidenceResult | None:
    if not genomic_hgvs_grch38:
        return None
    record = _get_noncoding_index().get(genomic_hgvs_grch38)
    if record is None:
        return None
    label = f"{record.gene} {record.region}" + (f" {record.common_name}" if record.common_name else "")
    matched_data = {
        "sheet": "noncoding_hotspots",
        "gene": record.gene,
        "region": record.region,
        "commonName": record.common_name or None,
        "genomicHgvsGRCh38": record.genomic_hgvs_grch38,
        "transcriptHgvs": record.transcript_hgvs,
        "mutationCount": record.position_total_samples,
        "variantCount": record.same_change_samples,
        "countSources": {"residue": SOURCE_NONCODING, "change": SOURCE_NONCODING},
        "source": record.source,
    }
    total, same = record.position_total_samples, record.same_change_samples
    if total >= OS3_RESIDUE_THRESHOLD and same >= SAME_CHANGE_THRESHOLD:
        return EvidenceResult(
            score=4,
            evidenceCode="OS3",
            evidenceStatement=(
                f"Recurrent non-coding hotspot ({label}) with at least 50 tumor samples mutated at the position "
                f"({total}) and at least 10 with the same change ({same})."
            ),
            status="applied",
            source="cancerhotspots",
            matchedData=matched_data,
            dataAbsentReason=None,
        )
    if same >= SAME_CHANGE_THRESHOLD:
        return EvidenceResult(
            score=2,
            evidenceCode="OM3",
            evidenceStatement=(
                f"Recurrent non-coding hotspot ({label}) with fewer than 50 tumor samples mutated at the position "
                f"({total}), but at least 10 with the same change ({same})."
            ),
            status="applied",
            source="cancerhotspots",
            matchedData=matched_data,
            dataAbsentReason=None,
        )
    # The table only keeps changes seen in >= 10 samples; it never supplies OP3.
    return None


@lru_cache(maxsize=1)
def _get_hotspot_index() -> HotspotIndex:
    workbook_rows = _read_workbook_rows(WORKBOOK_PATH)
    return HotspotIndex(
        snv_by_gene=_build_snv_index(workbook_rows.get("SNV-hotspots", [])),
        indel_by_gene=_build_indel_index(workbook_rows.get("INDEL-hotspots", [])),
    )


def _read_workbook_rows(workbook_path: Path) -> dict[str, list[dict[str, str]]]:
    if not workbook_path.exists():
        raise FileNotFoundError(workbook_path)

    with ZipFile(workbook_path) as workbook_zip:
        shared_strings = _load_shared_strings(workbook_zip)
        sheet_targets = _load_sheet_targets(workbook_zip)
        rows_by_sheet: dict[str, list[dict[str, str]]] = {}

        for sheet_name, target in sheet_targets.items():
            rows = list(_iter_sheet_rows(workbook_zip, target, shared_strings))
            if not rows:
                rows_by_sheet[sheet_name] = []
                continue

            header_row = rows[0]
            headers_by_column = {
                column: value.strip()
                for column, value in header_row.items()
                if value and value.strip()
            }

            data_rows: list[dict[str, str]] = []
            for row in rows[1:]:
                mapped_row = {
                    header: row.get(column, "").strip()
                    for column, header in headers_by_column.items()
                }
                if any(mapped_row.values()):
                    data_rows.append(mapped_row)

            rows_by_sheet[sheet_name] = data_rows

    return rows_by_sheet


def _load_shared_strings(workbook_zip: ZipFile) -> list[str]:
    if "xl/sharedStrings.xml" not in workbook_zip.namelist():
        return []

    root = ET.fromstring(workbook_zip.read("xl/sharedStrings.xml"))
    shared_strings: list[str] = []

    for item in root.findall("a:si", XML_NS):
        text_parts = [text_node.text or "" for text_node in item.iterfind(".//a:t", XML_NS)]
        shared_strings.append("".join(text_parts))

    return shared_strings


def _load_sheet_targets(workbook_zip: ZipFile) -> dict[str, str]:
    workbook_root = ET.fromstring(workbook_zip.read("xl/workbook.xml"))
    relationships_root = ET.fromstring(workbook_zip.read("xl/_rels/workbook.xml.rels"))

    relationships = {
        relationship.attrib.get("Id"): relationship.attrib.get("Target", "")
        for relationship in relationships_root
    }

    sheet_targets: dict[str, str] = {}
    for sheet in workbook_root.findall("a:sheets/a:sheet", XML_NS):
        relationship_id = sheet.attrib.get(
            "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
        )
        sheet_name = sheet.attrib.get("name")
        if not relationship_id or not sheet_name:
            continue
        target = relationships.get(relationship_id)
        if target:
            sheet_targets[sheet_name] = target

    return sheet_targets


def _iter_sheet_rows(
    workbook_zip: ZipFile,
    sheet_target: str,
    shared_strings: list[str],
) -> list[dict[str, str]]:
    sheet_root = ET.fromstring(workbook_zip.read("xl/" + sheet_target.lstrip("/")))

    for row in sheet_root.findall("a:sheetData/a:row", XML_NS):
        row_values: dict[str, str] = {}
        for cell in row.findall("a:c", XML_NS):
            cell_reference = cell.attrib.get("r", "")
            column_name = "".join(character for character in cell_reference if character.isalpha())
            row_values[column_name] = _extract_cell_text(cell, shared_strings)
        yield row_values


def _extract_cell_text(cell: ET.Element, shared_strings: list[str]) -> str:
    cell_type = cell.attrib.get("t")
    if cell_type == "inlineStr":
        return "".join(text_node.text or "" for text_node in cell.iterfind(".//a:t", XML_NS))

    raw_value = cell.findtext("a:v", default="", namespaces=XML_NS)
    if cell_type == "s" and raw_value:
        return shared_strings[int(raw_value)]
    return raw_value


def _build_snv_index(rows: list[dict[str, str]]) -> dict[str, tuple[SnpHotspotRecord, ...]]:
    records_by_gene: dict[str, list[SnpHotspotRecord]] = {}

    for row in rows:
        gene = row.get("Hugo_Symbol", "")
        position = _parse_int(row.get("Amino_Acid_Position"))
        mutation_count = _parse_int(row.get("Mutation_Count"))
        alt_amino_acid, variant_count = _split_counted_value(row.get("Variant_Amino_Acid"))
        ref_amino_acid = row.get("ref") or _split_counted_value(row.get("Reference_Amino_Acid"))[0]

        if not gene or position is None or mutation_count is None:
            continue
        if not ref_amino_acid or not alt_amino_acid or variant_count is None:
            continue
        if len(ref_amino_acid) != 1 or len(alt_amino_acid) != 1:
            continue

        records_by_gene.setdefault(gene, []).append(
            SnpHotspotRecord(
                gene=gene,
                position=position,
                ref_amino_acid=ref_amino_acid,
                alt_amino_acid=alt_amino_acid,
                mutation_count=mutation_count,
                variant_count=variant_count,
            )
        )

    return {gene: tuple(records) for gene, records in records_by_gene.items()}


def _build_indel_index(rows: list[dict[str, str]]) -> dict[str, tuple[IndelHotspotRecord, ...]]:
    records_by_gene: dict[str, list[IndelHotspotRecord]] = {}

    for row in rows:
        gene = row.get("Hugo_Symbol", "")
        mutation_count = _parse_int(row.get("Mutation_Count"))
        variant_event, variant_count = _split_counted_value(row.get("Variant_Amino_Acid"))
        hotspot_position = row.get("Amino_Acid_Position", "")

        if not gene or mutation_count is None or not variant_event or variant_count is None:
            continue

        event_start, event_end = _parse_protein_event_bounds(variant_event)

        records_by_gene.setdefault(gene, []).append(
            IndelHotspotRecord(
                gene=gene,
                hotspot_position=hotspot_position,
                event=variant_event,
                event_start=event_start,
                event_end=event_end,
                mutation_count=mutation_count,
                variant_count=variant_count,
            )
        )

    return {gene: tuple(records) for gene, records in records_by_gene.items()}


def _split_counted_value(value: str | None) -> tuple[str | None, int | None]:
    if not value:
        return None, None

    parts = value.split(":", maxsplit=1)
    label = parts[0].strip()
    count = _parse_int(parts[1]) if len(parts) == 2 else None
    return (label or None), count


def _parse_int(value: str | None) -> int | None:
    if value is None:
        return None

    stripped = value.strip()
    if not stripped:
        return None

    try:
        return int(float(stripped))
    except ValueError:
        return None


def _match_transcript_consequence(
    gene_symbol: str,
    consequence: TranscriptConsequence,
    hotspot_index: HotspotIndex,
) -> EvidenceResult | None:
    if consequence.proteinEventType == "substitution":
        return _match_snv_consequence(gene_symbol, consequence, hotspot_index)

    if consequence.proteinEventType in INDIRECT_EVENT_TYPES:
        return _match_indel_consequence(gene_symbol, consequence, hotspot_index)

    return None


def _match_snv_consequence(
    gene_symbol: str,
    consequence: TranscriptConsequence,
    hotspot_index: HotspotIndex,
) -> EvidenceResult | None:
    if not consequence.proteinHgvs:
        return None

    match = re.match(r"^p\.([A-Z*])(\d+)([A-Z*=])$", consequence.proteinHgvs)
    if not match:
        return None

    ref_amino_acid, position_text, alt_amino_acid = match.groups()
    position = int(position_text)

    cancer_hotspots_record = next(
        (
            record
            for record in hotspot_index.snv_by_gene.get(gene_symbol, ())
            if record.position == position
            and record.ref_amino_acid == ref_amino_acid
            and record.alt_amino_acid == alt_amino_acid
        ),
        None,
    )
    supplement = _get_supplement_index()
    supplement_change = supplement.change_patients.get(
        (gene_symbol, f"{ref_amino_acid}{position}{alt_amino_acid}")
    )
    supplement_residue = supplement.residue_patients.get((gene_symbol, f"{ref_amino_acid}{position}"))

    # The supplement only contributes when it has this exact change (>= 10 patients);
    # a residue count alone cannot create hotspot evidence.
    if cancer_hotspots_record is None and supplement_change is None:
        return None

    residue_count, residue_source = _higher_count(
        cancer_hotspots_record.mutation_count if cancer_hotspots_record else None,
        supplement_residue,
    )
    change_count, change_source = _higher_count(
        cancer_hotspots_record.variant_count if cancer_hotspots_record else None,
        supplement_change,
    )
    return _build_hotspot_match_result(
        residue_count,
        change_count,
        consequence,
        {
            "sheet": "SNV-hotspots" if cancer_hotspots_record else "hotspots_supplement",
            "gene": gene_symbol,
            "position": position,
            "refAminoAcid": ref_amino_acid,
            "altAminoAcid": alt_amino_acid,
            "cancerHotspotsMutationCount": cancer_hotspots_record.mutation_count if cancer_hotspots_record else None,
            "cancerHotspotsVariantCount": cancer_hotspots_record.variant_count if cancer_hotspots_record else None,
            "supplementResiduePatients": supplement_residue,
            "supplementChangePatients": supplement_change,
            "countSources": {"residue": residue_source, "change": change_source},
        },
    )


def _higher_count(cancer_hotspots_count: int | None, supplement_count: int | None) -> tuple[int, str]:
    """Higher of the two counts (ties go to Cancer Hotspots), with its source."""
    if supplement_count is not None and (cancer_hotspots_count is None or supplement_count > cancer_hotspots_count):
        return supplement_count, SOURCE_SUPPLEMENT
    return cancer_hotspots_count or 0, SOURCE_CANCER_HOTSPOTS


def _match_indel_consequence(
    gene_symbol: str,
    consequence: TranscriptConsequence,
    hotspot_index: HotspotIndex,
) -> EvidenceResult | None:
    if not consequence.proteinHgvs:
        return None

    event_key = consequence.proteinHgvs.removeprefix("p.")
    if not event_key:
        return None

    for record in hotspot_index.indel_by_gene.get(gene_symbol, ()):
        if record.event != event_key:
            continue
        if not _positions_compatible(consequence, record):
            continue

        return _build_hotspot_match_result(
            record.mutation_count,
            record.variant_count,
            consequence,
            {
                "sheet": "INDEL-hotspots",
                "gene": gene_symbol,
                "position": record.hotspot_position,
                "event": record.event,
            },
        )

    return None


def _positions_compatible(
    consequence: TranscriptConsequence,
    record: IndelHotspotRecord,
) -> bool:
    consequence_start, consequence_end = _parse_consequence_event_bounds(consequence)

    if consequence_start is None or consequence_end is None:
        if consequence.proteinStart is None or consequence.proteinEnd is None:
            return True
        consequence_start = consequence.proteinStart
        consequence_end = consequence.proteinEnd

    if record.event_start is not None and record.event_end is not None:
        return (
            consequence_start == record.event_start
            and consequence_end == record.event_end
        )

    hotspot_start, hotspot_end = _parse_hotspot_position_bounds(record.hotspot_position)
    if hotspot_start is not None and hotspot_end is not None:
        return hotspot_start <= consequence_start and consequence_end <= hotspot_end

    return True


def _parse_consequence_event_bounds(
    consequence: TranscriptConsequence,
) -> tuple[int | None, int | None]:
    if not consequence.proteinHgvs:
        return None, None

    return _parse_protein_event_bounds(consequence.proteinHgvs.removeprefix("p."))


def _parse_protein_event_bounds(event: str) -> tuple[int | None, int | None]:
    # OM1 uses a parallel local parser for the same localized event shapes.
    # If these rules change, review app/services/evidence/om1.py as well.
    match = re.match(
        r"^[A-Z*](\d+)(?:_[A-Z*](\d+))?(?:delins[A-Z*]+|ins[A-Z*]+|del|dup)$",
        event,
    )
    if not match:
        return None, None

    start_text, end_text = match.groups()
    start = int(start_text)
    end = int(end_text) if end_text is not None else start
    return start, end


def _parse_hotspot_position_bounds(position: str) -> tuple[int | None, int | None]:
    if not position:
        return None, None

    range_match = re.match(r"^(\d+)-(\d+)$", position)
    if range_match:
        start_text, end_text = range_match.groups()
        return int(start_text), int(end_text)

    single_position = _parse_int(position)
    if single_position is not None:
        return single_position, single_position

    return None, None


def _build_hotspot_match_result(
    mutation_count: int,
    variant_count: int,
    consequence: TranscriptConsequence,
    matched_data: dict[str, object],
) -> EvidenceResult:
    count_sources = matched_data.get("countSources") or {}
    uses_supplement = SOURCE_SUPPLEMENT in count_sources.values()
    enriched_matched_data = {
        **matched_data,
        "transcriptRefSeq": consequence.transcriptRefSeq,
        "proteinHgvs": consequence.proteinHgvs,
        "proteinEventType": consequence.proteinEventType,
        "proteinStart": consequence.proteinStart,
        "proteinEnd": consequence.proteinEnd,
        "mutationCount": mutation_count,
        "variantCount": variant_count,
    }

    if uses_supplement and variant_count >= SAME_CHANGE_THRESHOLD:
        residue_text = f"{mutation_count}, {count_sources.get('residue')}"
        change_text = f"{variant_count}, {count_sources.get('change')}"
        if mutation_count >= OS3_RESIDUE_THRESHOLD:
            return EvidenceResult(
                score=4,
                evidenceCode="OS3",
                evidenceStatement=(
                    "Located in a cancer hotspot with at least 50 observed mutations at the residue "
                    f"({residue_text}) and at least 10 occurrences of the same protein event ({change_text})."
                ),
                status="applied",
                source="cancerhotspots",
                matchedData=enriched_matched_data,
                dataAbsentReason=None,
            )
        return EvidenceResult(
            score=2,
            evidenceCode="OM3",
            evidenceStatement=(
                "Located in a cancer hotspot with fewer than 50 observed mutations at the residue "
                f"({residue_text}), but at least 10 occurrences of the same protein event ({change_text})."
            ),
            status="applied",
            source="cancerhotspots",
            matchedData=enriched_matched_data,
            dataAbsentReason=None,
        )

    if mutation_count >= 50 and variant_count >= 10:
        return EvidenceResult(
            score=4,
            evidenceCode="OS3",
            evidenceStatement=(
                "Located in Cancer Hotspots with at least 50 observed mutations "
                f"({mutation_count}) and at least 10 occurrences of the same protein event ({variant_count})."
            ),
            status="applied",
            source="cancerhotspots",
            matchedData=enriched_matched_data,
            dataAbsentReason=None,
        )

    if variant_count >= 10:
        return EvidenceResult(
            score=2,
            evidenceCode="OM3",
            evidenceStatement=(
                "Located in Cancer Hotspots with fewer than 50 total observed mutations "
                f"({mutation_count}), but at least 10 occurrences of the same protein event ({variant_count})."
            ),
            status="applied",
            source="cancerhotspots",
            matchedData=enriched_matched_data,
            dataAbsentReason=None,
        )

    return EvidenceResult(
        score=1,
        evidenceCode="OP3",
        evidenceStatement=(
            "Located in Cancer Hotspots, but the same protein event was observed fewer than 10 times "
            f"({variant_count})."
        ),
        status="applied",
        source="cancerhotspots",
        matchedData=enriched_matched_data,
        dataAbsentReason=None,
    )
