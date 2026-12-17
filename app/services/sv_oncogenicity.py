"""Structural-variant oncogenicity (sv-oncogenicity-design.md).

Classifies a structural variant's effect on each gene it touches as Possibly
oncogenic or VUS, with the reason. The rules are this project's own, built from
published pieces, and not validated. Sections, in order of use:

1. Parse and validate one VCF row. A row is pasted unchanged: exactly the 8
   fixed columns ``CHROM POS ID REF ALT QUAL FILTER INFO``, separated by tabs or
   spaces. FORMAT and sample columns are refused so no sample data reaches the
   service. The rules never use the ``ID`` column. VCF coordinates (1-based; for a symbolic SV, ``POS`` is the base
   before the event) become 0-based, half-open: start = ``POS``, end = ``END``;
   for an insertion, start = end = ``POS``. The SV type comes from ``INFO/SVTYPE``;
   ``ALT`` is read only for the length of a literal insertion without ``SVLEN``.
2. Curated data: the CGI catalog (which genes CGI lists as amplified in which
   tumor types; ``cancer_acronym`` can hold several codes separated by commas),
   ``data/cgi_tumor_types.csv`` (CGI codes per ``TumorType``; the pan-cancer code
   ``CANCER`` never counts), and the OncoKB RefSeq transcript per build.
3. Genomics server client (``GENOMICS_SERVER_URL``): chromosome accessions,
   ``find-the-gene`` (in windows of at most 10 Mb, since one call over a
   chromosome arm times out at Heroku's 30-second limit), and transcript
   coordinates. Coordinates are 0-based, half-open. Timeouts, network errors,
   429 and 5xx are retried.
4. Ensembl VEP region endpoint: the SV as a symbolic VCF line, clipped to each
   gene +/- 5 kb, with the gene symbol in the ID column so results map back to
   genes. One POST per SV; retries and pacing as for simple-variant VEP calls.
5. Rules, per SV x gene:
   1. Possibly oncogenic: loss of function in a tumor suppressor (OncoKB TSG or
      ONCOGENE_AND_TSG), from a VEP loss-of-function term or from the
      transcript's coordinates (deletion of coding sequence; disrupting
      inversion; frameshifting insertion or tandem duplication with NMD
      predicted).
   2. Possibly oncogenic: amplification of an oncogene (OncoKB ONCOGENE or
      ONCOGENE_AND_TSG): copy number >= 5 over the whole coding sequence, and
      the Cancer Genome Interpreter (CGI) catalog lists amplification of the gene
      as a driver in the patient's tumor type.
   3. VUS otherwise: not a cancer gene; rules don't apply; not enough information.
   Without the sequence, the new stop codon after a frameshift is approximated
   by the frameshift's position when predicting NMD.
6. Pipeline for one SV: genes from ``find-the-gene`` on the SV +/- 5 kb (an
   inversion's genes include those it flips whole, which are intact: VUS, with
   no transcript or VEP lookups); each gene's OncoKB role (a non-cancer
   gene is VUS with no further calls); for cancer genes, the transcript (OncoKB
   RefSeq for the build, else the gene's MANE transcript) and its coordinates,
   when a rule tested uses them; for tumor suppressors, VEP, except for a gene
   a deletion or duplication covers whole (with its flanks, at every end of the
   breakpoint windows), which needs neither transcript nor VEP (a whole-gene
   deletion is a loss of function, a whole-gene duplication isn't); then the
   rules. Genomics server lookups run in parallel; if the server can't be
   reached after retries, the request fails rather than giving a VUS.
7. FHIR Observation per SV x gene: classification (``possibly-oncogenic`` or
   ``vus``) with the reason as text; the gene (``gene-studied``, LOINC 48018-6,
   coded with its HGNC ID) and the build (``reference-sequence-assembly``, LOINC
   62374-4), as in the Genomics Reporting IG; one component per rule, for
   every gene, a rule that doesn't apply being not met (code: the rule;
   ``valueBoolean``: met or not; ``interpretation.text``: why;
   ``dataAbsentReason`` when there isn't enough information); the row as
   submitted (``submitted-variant`` extension, ``ID`` included); the tumor type
   when given; and ``method``.
"""

from __future__ import annotations

import csv
import logging
import os
import re
import time
from dataclasses import dataclass, field
from datetime import datetime, timezone
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from itertools import product
from pathlib import Path

import httpx

from app.models.prediction import (
    Annotation,
    CodeableConcept,
    Coding,
    Extension,
    ObservationComponent,
    OncogenicityObservation,
)
from app.models.requests import GenomeBuild
from app.models.tumor_types import TumorType
from app.services.annotation.variant_annotator import (
    VEP_RETRYABLE_STATUS_CODES,
    _get_vep_max_retries,
    _get_vep_retry_delay,
    _pace_vep_request,
)
from app.services.evidence.gene_roles import (
    GENE_ROLE_BOTH,
    GENE_ROLE_ONCOGENE,
    GENE_ROLE_TSG,
    classify_base_gene_role,
)
from app.services.fhir.observation_builder import (
    DATA_ABSENT_REASON_SYSTEM,
    PROTOTYPE_DISCLAIMER,
    SUBMITTED_VARIANT_EXTENSION_URL,
    TUMOR_TYPE_EXTENSION_URL,
    _build_concept,
    _build_method,
)


logger = logging.getLogger(__name__)


# --- Parse and validate one VCF row ------------------------------------------------------------------


VCF_FIXED_COLUMNS = 8
SUPPORTED_SV_TYPES = ("DEL", "DUP", "INS", "INV", "CNV")
TYPES_NEEDING_END = ("DEL", "DUP", "INV", "CNV")
SUPPORTED_CHROMOSOMES = tuple(str(number) for number in range(1, 23)) + ("X", "Y")
MITOCHONDRIAL_CHROMOSOMES = ("M", "MT")
REF_PATTERN = re.compile(r"^[ACGTN]+$", re.IGNORECASE)
LITERAL_ALT_PATTERN = re.compile(r"^[ACGTN]+$", re.IGNORECASE)
INTEGER_PATTERN = re.compile(r"^[+-]?\d+$")


class VcfRowError(ValueError):
    """A VCF row that is invalid or unsupported."""


@dataclass(frozen=True, slots=True)
class StructuralVariant:
    chromosome: str  # without "chr": "1".."22", "X", "Y"
    start: int  # 0-based, half-open
    end: int
    sv_type: str  # DEL, DUP, INS, INV, CNV
    copy_number: float | None = None
    insertion_length: int | None = None
    cipos: tuple[int, int] | None = None
    ciend: tuple[int, int] | None = None


def parse_vcf_row(row: str) -> StructuralVariant:
    """Parse one row, or raise ``VcfRowError`` naming the problem."""
    columns = row.split()
    if len(columns) != VCF_FIXED_COLUMNS:
        if len(columns) > VCF_FIXED_COLUMNS:
            raise VcfRowError(
                f"has {len(columns)} columns; only the 8 fixed VCF columns are accepted "
                "(CHROM POS ID REF ALT QUAL FILTER INFO), not FORMAT or sample columns"
            )
        raise VcfRowError(
            f"has {len(columns)} columns; the 8 fixed VCF columns are required "
            "(CHROM POS ID REF ALT QUAL FILTER INFO)"
        )
    chrom_value, pos_value, _id_never_read, ref, alt, _qual, _filter, info_value = columns

    chromosome = _parse_chromosome(chrom_value)
    if not INTEGER_PATTERN.match(pos_value) or int(pos_value) < 1:
        raise VcfRowError(f"POS '{pos_value}' is not a positive integer")
    pos = int(pos_value)
    if not REF_PATTERN.match(ref):
        raise VcfRowError(f"REF '{ref}' must be A, C, G, T or N bases")

    info = _parse_info(info_value)
    sv_type = _resolve_sv_type(info.get("SVTYPE"))

    end: int | None = None
    if "END" in info:
        end_value = info["END"] or ""
        if not INTEGER_PATTERN.match(end_value):
            raise VcfRowError(f"END '{end_value}' is not an integer")
        end = int(end_value)
        if end < pos:
            raise VcfRowError(f"END {end} is before POS {pos}")
    if sv_type in TYPES_NEEDING_END and end is None:
        raise VcfRowError(f"END is required for SVTYPE {sv_type}")

    copy_number = _parse_copy_number(info)
    if sv_type == "CNV" and copy_number is None:
        raise VcfRowError("CN is required for SVTYPE CNV")

    svlen = _parse_optional_integer(info, "SVLEN")
    cipos = _parse_confidence_interval(info, "CIPOS")
    ciend = _parse_confidence_interval(info, "CIEND")

    if sv_type == "INS":
        start = stop = pos
        insertion_length = abs(svlen) if svlen is not None else _literal_insertion_length(ref, alt)
    else:
        start, stop = pos, end if end is not None else pos
        insertion_length = None

    return StructuralVariant(
        chromosome=chromosome,
        start=start,
        end=stop,
        sv_type=sv_type,
        copy_number=copy_number,
        insertion_length=insertion_length,
        cipos=cipos,
        ciend=ciend,
    )


def _parse_chromosome(value: str) -> str:
    bare = value[3:] if value.lower().startswith("chr") else value
    bare = bare.upper()
    if bare in MITOCHONDRIAL_CHROMOSOMES:
        raise VcfRowError("chrM (M or MT) is not supported")
    if bare not in SUPPORTED_CHROMOSOMES:
        raise VcfRowError(f"CHROM '{value}' is not a supported chromosome (1-22, X, Y, with or without 'chr')")
    return bare


def _parse_info(value: str) -> dict[str, str | None]:
    info: dict[str, str | None] = {}
    if value == ".":
        return info
    for item in value.split(";"):
        if not item:
            continue
        key, separator, item_value = item.partition("=")
        info[key] = item_value if separator else None
    return info


def _resolve_sv_type(svtype_value: str | None) -> str:
    """The SV type, from INFO/SVTYPE only; ALT is not used for it."""
    if not svtype_value:
        # SVTYPE is what marks a row as a structural variant, so it is always required.
        raise VcfRowError("SVTYPE is required in INFO")
    svtype = svtype_value.upper()
    if svtype == "BND":
        raise VcfRowError("breakend (BND) rows are not supported")
    if svtype not in SUPPORTED_SV_TYPES:
        raise VcfRowError(f"SVTYPE '{svtype_value}' is not supported (DEL, DUP, INS, INV, CNV)")
    return svtype


def _parse_copy_number(info: dict[str, str | None]) -> float | None:
    if "CN" not in info:
        return None
    value = info["CN"] or ""
    try:
        copy_number = float(value)
    except ValueError:
        raise VcfRowError(f"CN '{value}' is not a number") from None
    if copy_number < 0 or copy_number != copy_number:
        raise VcfRowError(f"CN '{value}' must be a non-negative number")
    return copy_number


def _parse_optional_integer(info: dict[str, str | None], key: str) -> int | None:
    if key not in info:
        return None
    value = info[key] or ""
    if not INTEGER_PATTERN.match(value):
        raise VcfRowError(f"{key} '{value}' is not an integer")
    return int(value)


def _parse_confidence_interval(info: dict[str, str | None], key: str) -> tuple[int, int] | None:
    if key not in info:
        return None
    value = info[key] or ""
    parts = value.split(",")
    if len(parts) != 2 or not all(INTEGER_PATTERN.match(part) for part in parts):
        raise VcfRowError(f"{key} '{value}' must be two integers 'a,b'")
    low, high = int(parts[0]), int(parts[1])
    if not low <= 0 <= high:
        raise VcfRowError(f"{key} '{value}' must have a <= 0 <= b")
    return low, high


def _literal_insertion_length(ref: str, alt: str) -> int | None:
    """For an insertion without SVLEN: a literal ALT is the REF base followed by the inserted bases."""
    if not LITERAL_ALT_PATTERN.match(alt):
        return None
    inserted = len(alt) - len(ref)
    return inserted if inserted > 0 else None


# --- Curated data: CGI catalog, CGI codes per tumor type, OncoKB transcripts -------------------------


DATA_DIR = Path(__file__).resolve().parents[2] / "data"
CGI_GENES_PATH = DATA_DIR / "cgi_cancer_genes_upon_mutations_or_CNAs.tsv"
CGI_TUMOR_TYPES_PATH = DATA_DIR / "cgi_tumor_types.csv"
ONCOKB_GENE_LIST_PATH = DATA_DIR / "OncoKB_CancerGeneList.tsv"
CGI_PAN_CANCER_CODE = "CANCER"


@lru_cache(maxsize=1)
def load_cgi_amplification_codes() -> dict[str, frozenset[str]]:
    """{gene symbol (upper case): CGI tumor codes where amplification is listed}."""
    codes: dict[str, set[str]] = {}
    with CGI_GENES_PATH.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if (row.get("alteration") or "").strip().lower() != "amplification":
                continue
            gene = (row.get("gene") or "").strip().upper()
            for code in (row.get("cancer_acronym") or "").split(","):
                code = code.strip()
                if gene and code:
                    codes.setdefault(gene, set()).add(code)
    return {gene: frozenset(gene_codes) for gene, gene_codes in codes.items()}


@lru_cache(maxsize=1)
def load_cgi_tumor_type_codes() -> dict[str, frozenset[str]]:
    """{TumorType: CGI codes}; tumor types not in the file have no mapping."""
    mapping: dict[str, frozenset[str]] = {}
    with CGI_TUMOR_TYPES_PATH.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            codes = {code.strip() for code in (row.get("cgiCodes") or "").split(";") if code.strip()}
            codes.discard(CGI_PAN_CANCER_CODE)
            mapping[(row.get("tumorType") or "").strip()] = frozenset(codes)
    return mapping


def cgi_tumor_codes(tumor_type: TumorType | None) -> frozenset[str] | None:
    """CGI codes for the tumor type, or None when there is no tumor type or no mapping."""
    if tumor_type is None:
        return None
    codes = load_cgi_tumor_type_codes().get(tumor_type)
    return codes or None


def cgi_lists_amplification(gene: str, tumor_codes: frozenset[str]) -> bool:
    return bool(load_cgi_amplification_codes().get(gene.upper(), frozenset()) & tumor_codes)


@lru_cache(maxsize=1)
def load_oncokb_transcripts() -> dict[str, dict[str, str]]:
    """{gene symbol (upper case): {"GRCh37": NM_..., "GRCh38": NM_...}}, NM_ entries only."""
    transcripts: dict[str, dict[str, str]] = {}
    with ONCOKB_GENE_LIST_PATH.open(newline="", encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            symbol = (row.get("Hugo Symbol") or "").strip().upper()
            if not symbol:
                continue
            by_build = {}
            for build in ("GRCh37", "GRCh38"):
                refseq = (row.get(f"{build} RefSeq") or "").strip()
                if refseq.startswith("NM_"):
                    by_build[build] = refseq
            transcripts[symbol] = by_build
    return transcripts


def oncokb_transcript(gene: str, build: GenomeBuild) -> str | None:
    return load_oncokb_transcripts().get(gene.upper(), {}).get(build)


# --- Genomics server client --------------------------------------------------------------------------


DEFAULT_GENOMICS_SERVER_URL = "https://fhir-gen-ops.herokuapp.com"
GENOMICS_SERVER_TIMEOUT_SECONDS = 40.0
# Waits before each retry: a busy genomics server (one Heroku dyno, also serving the MTB app) needs time to catch up
GENOMICS_SERVER_RETRY_DELAYS_SECONDS = (2.0, 5.0, 10.0)
RETRYABLE_STATUS_CODES = {429, 500, 502, 503, 504}
# A single find-the-gene call over a chromosome arm times out at Heroku's 30-second limit.
FIND_THE_GENE_MAX_WINDOW = 10_000_000


class GenomicsServerError(Exception):
    """The genomics server could not answer after retries."""


class GenomicsServerRefusal(GenomicsServerError):
    """The genomics server answered, but refused the request (e.g. HTTP 400 for a transcript it doesn't have)."""


@dataclass(frozen=True, slots=True)
class GeneHit:
    symbol: str
    start: int  # 0-based, half-open, for the requested build
    end: int
    mane_transcripts: tuple[str, ...]
    hgnc_id: str | None = None  # e.g. "HGNC:583"


@dataclass(frozen=True, slots=True)
class TranscriptStructure:
    transcript: str
    strand: str  # "+" or "-"
    cds_start: int  # 0-based, half-open, genomic low..high
    cds_end: int
    exons: tuple[tuple[int, int], ...]  # in transcript order (exon 1 first), genomic [start, end)

    @property
    def tx_start(self) -> int:
        return min(start for start, _ in self.exons)

    @property
    def tx_end(self) -> int:
        return max(end for _, end in self.exons)


def _base_url() -> str:
    return os.getenv("GENOMICS_SERVER_URL", DEFAULT_GENOMICS_SERVER_URL).rstrip("/")


def _get_json(path: str, params: dict[str, str]):
    url = f"{_base_url()}{path}"
    last_problem = "no attempts made"
    for attempt in range(len(GENOMICS_SERVER_RETRY_DELAYS_SECONDS) + 1):
        try:
            response = httpx.get(url, params=params, timeout=GENOMICS_SERVER_TIMEOUT_SECONDS)
        except httpx.HTTPError as exc:
            last_problem = f"{type(exc).__name__}"
        else:
            if response.status_code == 200:
                try:
                    return response.json()
                except ValueError:
                    raise GenomicsServerError(f"{path}: invalid JSON response") from None
            if response.status_code not in RETRYABLE_STATUS_CODES:
                raise GenomicsServerRefusal(f"{path}: HTTP {response.status_code}")
            last_problem = f"HTTP {response.status_code}"
        if attempt < len(GENOMICS_SERVER_RETRY_DELAYS_SECONDS):
            time.sleep(GENOMICS_SERVER_RETRY_DELAYS_SECONDS[attempt])
    attempts = len(GENOMICS_SERVER_RETRY_DELAYS_SECONDS) + 1
    raise GenomicsServerError(f"{path}: {last_problem} after {attempts} attempts")


def _build_key(build: GenomeBuild) -> str:
    return "build37" if build == "GRCh37" else "build38"


def _parse_range(value: str) -> tuple[int, int]:
    """'NC_000005.10:112707497-112846239' -> (112707497, 112846239)."""
    _, _, span = value.rpartition(":")
    start, _, end = span.partition("-")
    return int(start), int(end)


@lru_cache(maxsize=64)
def get_chromosome_accession(chromosome: str, build: GenomeBuild) -> str:
    payload = _get_json("/utilities/get-feature-coordinates", {"chromosome": f"chr{chromosome}"})
    record = payload[0] if isinstance(payload, list) and payload else payload
    accession = record.get(f"{_build_key(build)}RefSeq") if isinstance(record, dict) else None
    if not accession:
        raise GenomicsServerError(f"no {build} accession for chr{chromosome}")
    return accession


def find_genes(chromosome: str, start: int, end: int, build: GenomeBuild) -> list[GeneHit]:
    """Genes intersecting [start, end), queried in windows of at most 10 Mb."""
    accession = get_chromosome_accession(chromosome, build)
    coordinate_key = f"{_build_key(build)}Coordinates"
    hits: dict[str, GeneHit] = {}
    window_start = max(start, 0)
    end = max(end, window_start + 1)
    windows = []
    while window_start < end:
        window_end = min(window_start + FIND_THE_GENE_MAX_WINDOW, end)
        windows.append(f"{accession}:{window_start}-{window_end}")
        window_start = window_end
    # Windows are fetched in parallel, and read in genomic order
    with ThreadPoolExecutor(max_workers=PARALLEL_REQUESTS) as pool:
        payloads = list(pool.map(lambda window: _get_json("/utilities/find-the-gene", {"range": window}), windows))
    for payload in payloads:
        for record in payload if isinstance(payload, list) else []:
            symbol = record.get("geneSymbol")
            coordinates = record.get(coordinate_key)
            if not symbol or not coordinates or symbol in hits:
                continue
            gene_start, gene_end = _parse_range(coordinates)
            hits[symbol] = GeneHit(
                symbol=symbol,
                start=gene_start,
                end=gene_end,
                mane_transcripts=tuple(record.get("MANE") or ()),
                hgnc_id=record.get("geneId") or None,
            )
    return list(hits.values())


def get_transcript_structure(transcript: str, build: GenomeBuild) -> TranscriptStructure | None:
    """Coding start/end, strand and exons; None when the server has none for this build."""
    accession = transcript.split(".")[0]
    payload = _get_json("/utilities/get-feature-coordinates", {"transcript": accession})
    record = payload[0] if isinstance(payload, list) and payload else payload
    if not isinstance(record, dict):
        return None
    key = _build_key(build)
    cds_start = record.get(f"{key}CDSStart")
    cds_end = record.get(f"{key}CDSEnd")
    strand = record.get(f"{key}Strand")
    exons: list[tuple[int, int]] = []
    for exon in sorted(record.get("exons") or [], key=lambda item: item.get("exonNumber", 0)):
        coordinates = exon.get(f"{key}Coordinates")
        if not coordinates:
            return None
        exons.append(_parse_range(coordinates))
    if cds_start is None or cds_end is None or strand not in {"+", "-"} or not exons:
        return None
    if not _cds_within_exons(int(cds_start), int(cds_end), exons):
        logger.warning("Coding start/end of %s fall outside its %s exons; coordinates not used", accession, build)
        return None
    return TranscriptStructure(
        transcript=record.get("transcript") or transcript,
        strand=strand,
        cds_start=int(cds_start),
        cds_end=int(cds_end),
        exons=tuple(exons),
    )


def _cds_within_exons(cds_start: int, cds_end: int, exons: list[tuple[int, int]]) -> bool:
    """Whether the coding start and end each fall inside an exon (all 0-based, half-open).

    Some coding starts on the genomics server are wrong (e.g. BCL9 on GRCh37); this keeps them from being used.
    """
    if cds_start >= cds_end:
        return False
    start_ok = any(start <= cds_start < end for start, end in exons)
    end_ok = any(start < cds_end <= end for start, end in exons)
    return start_ok and end_ok


# --- Ensembl VEP region endpoint ---------------------------------------------------------------------


VEP_REGION_URLS = {
    "GRCh38": "https://rest.ensembl.org/vep/homo_sapiens/region",
    "GRCh37": "https://grch37.rest.ensembl.org/vep/homo_sapiens/region",
}
VEP_REGION_TIMEOUT_SECONDS = 60.0
VEP_REGION_MAX_VARIANTS_PER_POST = 200


class VepRegionError(Exception):
    """VEP could not annotate the SV after retries."""


def build_vep_line(gene_symbol: str, chromosome: str, sv_type: str, start: int, end: int) -> str:
    """Symbolic VCF line for VEP. ``start``/``end`` are 0-based, half-open, so POS = start, END = end.

    ``sv_type`` is DEL, DUP, INS or INV; a CNV is passed as DEL (loss) or DUP (gain).
    """
    if sv_type == "INS":
        return f"{chromosome} {start} {gene_symbol} N <INS> . . SVTYPE=INS"
    return f"{chromosome} {start} {gene_symbol} N <{sv_type}> . . SVTYPE={sv_type};END={end}"


def fetch_consequence_terms(lines: list[str], build: GenomeBuild) -> dict[str, dict[str, list[str]]]:
    """Return {gene symbol: {transcript accession without version: consequence terms}}."""
    results: dict[str, dict[str, list[str]]] = {}
    for offset in range(0, len(lines), VEP_REGION_MAX_VARIANTS_PER_POST):
        chunk = lines[offset:offset + VEP_REGION_MAX_VARIANTS_PER_POST]
        for record in _post(chunk, build):
            gene_symbol = record.get("id")
            if not isinstance(gene_symbol, str):
                continue
            by_transcript = results.setdefault(gene_symbol, {})
            for row in record.get("transcript_consequences") or []:
                transcript = row.get("transcript_id")
                terms = row.get("consequence_terms")
                if isinstance(transcript, str) and isinstance(terms, list):
                    by_transcript[transcript.split(".")[0]] = [term for term in terms if isinstance(term, str)]
    return results


def _post(lines: list[str], build: GenomeBuild) -> list[dict]:
    max_retries = _get_vep_max_retries()
    problem = "no attempts made"
    for attempt in range(max_retries + 1):
        _pace_vep_request()
        response = None
        try:
            response = httpx.post(
                VEP_REGION_URLS[build],
                params={"refseq": "1"},
                json={"variants": lines},
                headers={"Accept": "application/json", "Content-Type": "application/json"},
                timeout=VEP_REGION_TIMEOUT_SECONDS,
            )
        except httpx.HTTPError as exc:
            problem = type(exc).__name__
        else:
            if response.status_code == 200:
                try:
                    payload = response.json()
                except ValueError:
                    raise VepRegionError("invalid JSON response") from None
                return [record for record in payload if isinstance(record, dict)] if isinstance(payload, list) else []
            problem = f"HTTP {response.status_code}"
            if response.status_code not in VEP_RETRYABLE_STATUS_CODES:
                raise VepRegionError(problem)
        if attempt < max_retries:
            time.sleep(_get_vep_retry_delay(response, attempt))
    raise VepRegionError(f"{problem} after {max_retries + 1} attempts")


# --- Rules, per SV x gene ----------------------------------------------------------------------------


AMPLIFICATION_MIN_COPY_NUMBER = 5.0
NORMAL_COPY_NUMBER = 2.0
NMD_PENULTIMATE_EXON_WINDOW = 50

VEP_LOF_TERMS = (
    "transcript_ablation",
    "feature_ablation",
    "exon_loss_variant",
    "stop_gained",
    "frameshift_variant",
    "splice_acceptor_variant",
    "splice_donor_variant",
    "start_lost",
)

CLASS_POSSIBLY_ONCOGENIC = "possibly-oncogenic"
CLASS_VUS = "vus"
REASON_NOT_CANCER_GENE = "not a cancer gene"
REASON_RULES_DONT_APPLY = "rules don't apply"
REASON_NOT_ENOUGH_INFORMATION = "not enough information"
RULE_LOF = "loss of function in a tumor suppressor"
RULE_AMPLIFICATION = "amplification of an oncogene"
OUTCOME_MET = "met"
OUTCOME_NOT_MET = "not met"
OUTCOME_NOT_ENOUGH_INFORMATION = "not enough information"

_FIRED = "fired"
_NOT_FIRED = "not fired"
_UNKNOWN_LENGTH = "unknown length"
_UNCERTAIN = "uncertain"
_MISSING = "missing"


@dataclass(frozen=True, slots=True)
class GeneContext:
    symbol: str
    role: str | None  # from gene_roles.classify_base_gene_role
    transcript: TranscriptStructure | None
    vep_terms: list[str] | None = None  # consequence terms on the transcript; None if VEP wasn't available
    vep_unavailable: bool = False
    # A deletion, duplication or inversion covers the whole gene (with its flanks) at every end of the breakpoint
    # windows; then no transcript is fetched unless a rule needs one (see _needs_transcript)
    contained: bool = False


@dataclass(frozen=True, slots=True)
class RuleOutcome:
    """The result of testing one rule: met, not met, or not enough information to tell."""

    rule: str  # RULE_LOF or RULE_AMPLIFICATION
    outcome: str  # OUTCOME_MET, OUTCOME_NOT_MET or OUTCOME_NOT_ENOUGH_INFORMATION
    statement: str


@dataclass(slots=True)
class SvGeneResult:
    gene: str
    classification: str
    reason: str
    detail: str
    rules: list[str] = field(default_factory=list)  # the rules that were met
    hgnc_id: str | None = None
    outcomes: list[RuleOutcome] = field(default_factory=list)  # both rules: tested, or not met because untested

    @property
    def text(self) -> str:
        label = "Possibly oncogenic" if self.classification == CLASS_POSSIBLY_ONCOGENIC else "VUS"
        return f"{label}: {self.reason}. {self.detail}".strip()


def effective_change(sv: StructuralVariant) -> str | None:
    """DEL, DUP, INS or INV; a CNV is DEL below copy number 2, DUP above, None at 2."""
    if sv.sv_type != "CNV":
        return sv.sv_type
    assert sv.copy_number is not None  # validation requires CN for CNV
    if sv.copy_number < NORMAL_COPY_NUMBER:
        return "DEL"
    if sv.copy_number > NORMAL_COPY_NUMBER:
        return "DUP"
    return None


def classify(
    sv: StructuralVariant,
    gene: GeneContext,
    tumor_codes: frozenset[str] | None,
    tumor_type: str | None,
) -> SvGeneResult:
    """Classify one gene. Both rules are reported: a rule not tested is not met, with the reason it doesn't apply."""
    result = _classify_tested_rules(sv, gene, tumor_codes, tumor_type)
    tested = {item.rule: item for item in result.outcomes}
    result.outcomes = [
        tested.get(rule) or RuleOutcome(rule, OUTCOME_NOT_MET, _untested_reason(rule, sv, gene))
        for rule in (RULE_LOF, RULE_AMPLIFICATION)
    ]
    # When the rules don't apply, the reason is why each rule wasn't met
    if result.classification == CLASS_VUS and result.reason == REASON_RULES_DONT_APPLY and effective_change(sv):
        result.detail = " ".join(item.statement for item in result.outcomes)
    return result


def _untested_reason(rule: str, sv: StructuralVariant, gene: GeneContext) -> str:
    """Why a rule wasn't tested for this gene and SV."""
    change = effective_change(sv)
    if rule == RULE_LOF:
        if gene.role not in {GENE_ROLE_TSG, GENE_ROLE_BOTH}:
            return f"{gene.symbol} isn't a tumor suppressor in OncoKB."
        return "Copy number 2 is neither a loss nor a gain."
    if gene.role not in {GENE_ROLE_ONCOGENE, GENE_ROLE_BOTH}:
        return f"{gene.symbol} isn't an oncogene in OncoKB."
    if change is None:
        return "Copy number 2 is neither a loss nor a gain."
    if change == "DEL":
        if sv.sv_type == "CNV":
            return f"Copy number {sv.copy_number:g} is a loss, not a gain."
        return "A deletion is a loss, not a gain."
    noun = _sv_noun(sv)
    article = "An" if noun[0] in "aeiou" else "A"
    return f"{article} {noun} isn't a copy number gain."


def _classify_tested_rules(
    sv: StructuralVariant,
    gene: GeneContext,
    tumor_codes: frozenset[str] | None,
    tumor_type: str | None,
) -> SvGeneResult:
    is_tsg = gene.role in {GENE_ROLE_TSG, GENE_ROLE_BOTH}
    is_oncogene = gene.role in {GENE_ROLE_ONCOGENE, GENE_ROLE_BOTH}
    if not (is_tsg or is_oncogene):
        return SvGeneResult(
            gene.symbol,
            CLASS_VUS,
            REASON_NOT_CANCER_GENE,
            f"{gene.symbol} is not an OncoKB oncogene or tumor suppressor.",
        )

    change = effective_change(sv)
    if change is None:
        return SvGeneResult(
            gene.symbol, CLASS_VUS, REASON_RULES_DONT_APPLY, "Copy number 2 is neither a loss nor a gain."
        )

    tests_lof = is_tsg and change in {"DEL", "DUP", "INS", "INV"}
    tests_amplification = is_oncogene and change == "DUP"
    if tests_lof and change == "INV" and gene.contained:
        # A gene flipped whole is intact; the inversion criteria are for genes it breaks
        statement = f"The inversion contains all of {gene.symbol} without breaking it, so the gene is intact."
        return SvGeneResult(
            gene.symbol, CLASS_VUS, REASON_RULES_DONT_APPLY, statement,
            outcomes=[RuleOutcome(RULE_LOF, OUTCOME_NOT_MET, statement)],
        )
    tx = gene.transcript
    if tx is None and _needs_transcript(sv, change, gene.contained, tests_lof, tests_amplification):
        statement = f"No reliable transcript coordinates for {gene.symbol}."
        outcomes = [
            RuleOutcome(rule, OUTCOME_NOT_ENOUGH_INFORMATION, statement)
            for rule, tested in ((RULE_LOF, tests_lof), (RULE_AMPLIFICATION, tests_amplification))
            if tested
        ]
        return SvGeneResult(
            gene.symbol, CLASS_VUS, REASON_NOT_ENOUGH_INFORMATION, statement, outcomes=outcomes
        )

    vep_note = " VEP was unavailable; coordinate checks only." if gene.vep_unavailable else ""
    outcomes: list[RuleOutcome] = []

    if tests_lof and change == "DEL" and gene.contained:
        # Losing the whole gene (a deletion, or a copy number below 2) removes its coding sequence
        verb = "includes" if sv.sv_type == "CNV" else "removes"
        outcomes.append(RuleOutcome(RULE_LOF, OUTCOME_MET, f"The {_sv_noun(sv)} {verb} all of {gene.symbol}."))
    elif tests_lof and change == "DUP" and gene.contained:
        # Duplicating a whole gene leaves a copy intact: not a loss of function (as the coordinate check would find)
        outcomes.append(RuleOutcome(
            RULE_LOF, OUTCOME_NOT_MET,
            f"The duplication contains all of {gene.symbol}; duplicating a whole gene isn't a loss of function.",
        ))
    elif tests_lof:
        outcome, detail = _lof_with_uncertainty(sv, change, tx, _sv_noun(sv))
        if outcome == _UNCERTAIN:
            outcomes.append(RuleOutcome(
                RULE_LOF, OUTCOME_NOT_ENOUGH_INFORMATION,
                f"Imprecise breakpoints could change the effect on {tx.transcript}.",
            ))
        elif outcome == _UNKNOWN_LENGTH:
            outcomes.append(RuleOutcome(RULE_LOF, OUTCOME_NOT_ENOUGH_INFORMATION, _sentence(detail)))
        elif outcome == _FIRED:
            outcomes.append(RuleOutcome(RULE_LOF, OUTCOME_MET, detail + vep_note))
        else:
            vep_term = _vep_lof_term(gene.vep_terms)
            if vep_term:
                outcomes.append(RuleOutcome(RULE_LOF, OUTCOME_MET, f"VEP gives {vep_term} on {tx.transcript}."))
            else:
                vep_finding = vep_note or " VEP finds no loss of function."
                outcomes.append(RuleOutcome(RULE_LOF, OUTCOME_NOT_MET, detail + vep_finding))

    if tests_amplification:
        kind, detail = _amplification(sv, gene.symbol, tx, tumor_codes, tumor_type)
        if kind == _FIRED:
            outcomes.append(RuleOutcome(RULE_AMPLIFICATION, OUTCOME_MET, detail))
        elif kind in {_UNCERTAIN, _MISSING}:
            outcomes.append(RuleOutcome(RULE_AMPLIFICATION, OUTCOME_NOT_ENOUGH_INFORMATION, _sentence(detail)))
        else:
            outcomes.append(RuleOutcome(RULE_AMPLIFICATION, OUTCOME_NOT_MET, detail))

    met = [item for item in outcomes if item.outcome == OUTCOME_MET]
    unknown = [item for item in outcomes if item.outcome == OUTCOME_NOT_ENOUGH_INFORMATION]
    if met:
        return SvGeneResult(
            gene.symbol,
            CLASS_POSSIBLY_ONCOGENIC,
            " and ".join(item.rule for item in met),
            " ".join(item.statement for item in met),
            [item.rule for item in met],
            outcomes=outcomes,
        )
    if unknown:
        return SvGeneResult(
            gene.symbol,
            CLASS_VUS,
            REASON_NOT_ENOUGH_INFORMATION,
            " ".join(item.statement for item in unknown),
            outcomes=outcomes,
        )
    detail = " ".join(item.statement for item in outcomes) or f"No rule covers this change in {gene.symbol}."
    return SvGeneResult(gene.symbol, CLASS_VUS, REASON_RULES_DONT_APPLY, detail, outcomes=outcomes)


def _sentence(text: str) -> str:
    """Capitalize and end with a full stop."""
    text = text.strip().rstrip(".")
    return text[:1].upper() + text[1:] + "."


# --- loss of function -------------------------------------------------------------------------


def _vep_lof_term(terms: list[str] | None) -> str | None:
    if not terms:
        return None
    for term in VEP_LOF_TERMS:
        if term in terms:
            return term
    if "feature_truncation" in terms and "coding_sequence_variant" in terms:
        return "feature_truncation with coding_sequence_variant"
    return None


def _lof_with_uncertainty(
    sv: StructuralVariant, change: str, tx: TranscriptStructure, noun: str
) -> tuple[str, str]:
    """Coordinate check at the reported breakpoints, then at the ends of each confidence interval.

    When no loss of function is found, the detail says why; a distance from the coding sequence is the
    smallest over every combination of breakpoints.
    """
    corners = _breakpoint_corners(sv)
    extents = [(sv.start, sv.end), *corners]
    reported = _lof_by_coordinates(change, sv.start, sv.end, sv.insertion_length, tx, noun, extents)
    if corners and any(
        _lof_by_coordinates(change, start, end, sv.insertion_length, tx, noun, extents)[0] != reported[0]
        for start, end in corners
    ):
        return _UNCERTAIN, ""
    return reported


def _sv_noun(sv: StructuralVariant) -> str:
    """How the SV is named in a statement: deletion, duplication, insertion, inversion, copy number loss or gain."""
    if sv.sv_type == "CNV":
        assert sv.copy_number is not None
        return "copy number loss" if sv.copy_number < NORMAL_COPY_NUMBER else "copy number gain"
    return {"DEL": "deletion", "DUP": "duplication", "INS": "insertion", "INV": "inversion"}[sv.sv_type]


def _bases_from_coding(extents: list[tuple[int, int]], tx: TranscriptStructure) -> int | None:
    """Fewest bases between any of the extents and the coding sequence; None if one of them overlaps it."""
    gaps = []
    for start, end in extents:
        for part_start, part_end in _coding_parts(tx):
            if start < part_end and part_start < end:
                return None
            gaps.append(part_start - end if end <= part_start else start - part_end)
    return min(gaps) if gaps else None


def _outside_coding(noun: str, extents: list[tuple[int, int]], tx: TranscriptStructure) -> str:
    bases = _bases_from_coding(extents, tx)
    if bases is None:
        return f"The {noun} lies outside the coding sequence of {tx.transcript} at its reported breakpoints."
    if bases == 0:
        return f"The {noun} borders the coding sequence of {tx.transcript} without reaching it."
    unit = "base" if bases == 1 else "bases"
    return f"The {noun} lies {bases:,} {unit} outside the coding sequence of {tx.transcript}."


NO_NMD_PLACE = "(it's in the last exon, or near the end of the second-to-last exon)"


def _breakpoint_corners(sv: StructuralVariant) -> list[tuple[int, int]]:
    starts = {sv.start + offset for offset in (sv.cipos or (0, 0))}
    if sv.sv_type == "INS":
        return [(start, start) for start in starts] if sv.cipos and sv.cipos != (0, 0) else []
    ends = {sv.end + offset for offset in (sv.ciend or (0, 0))}
    if len(starts) == 1 and len(ends) == 1:
        return []
    return [(start, end) for start, end in product(starts, ends) if start <= end]


def _coding_parts(tx: TranscriptStructure) -> list[tuple[int, int]]:
    parts = []
    for start, end in tx.exons:
        part = (max(start, tx.cds_start), min(end, tx.cds_end))
        if part[0] < part[1]:
            parts.append(part)
    return parts


def _overlaps_coding(start: int, end: int, tx: TranscriptStructure) -> bool:
    return any(start < part_end and part_start < end for part_start, part_end in _coding_parts(tx))


def _coding_bases_in(start: int, end: int, tx: TranscriptStructure) -> int:
    return sum(max(0, min(end, part_end) - max(start, part_start)) for part_start, part_end in _coding_parts(tx))


def _lof_by_coordinates(
    change: str,
    start: int,
    end: int,
    insertion_length: int | None,
    tx: TranscriptStructure,
    noun: str,
    extents: list[tuple[int, int]],
) -> tuple[str, str]:
    """Whether the SV is a loss of function by coordinates, with the reason either way."""
    if change == "DEL":
        if _overlaps_coding(start, end, tx):
            return _FIRED, f"The {noun} removes coding sequence of {tx.transcript}."
        return _NOT_FIRED, _outside_coding(noun, extents, tx)

    if change == "INV":
        in_cds = [tx.cds_start < breakpoint < tx.cds_end for breakpoint in (start, end)]
        if in_cds[0] != in_cds[1]:
            return _FIRED, f"The inversion has one breakpoint between the start and stop codons of {tx.transcript}."
        if _overlaps_coding(start, end, tx):
            return _FIRED, f"The inversion contains coding sequence of {tx.transcript}."
        if in_cds[0]:
            return _NOT_FIRED, (
                f"Both breakpoints of the inversion are in the same intron of {tx.transcript}, "
                "so no coding sequence is inverted."
            )
        return _NOT_FIRED, _outside_coding(noun, extents, tx)

    if change == "INS":
        if not any(part_start < start < part_end for part_start, part_end in _coding_parts(tx)):
            return _NOT_FIRED, _outside_coding(noun, extents, tx)
        if insertion_length is None:
            return _UNKNOWN_LENGTH, f"the insertion in coding sequence of {tx.transcript} has no known length"
        shift_position = start if tx.strand == "+" else start - 1
        if insertion_length % 3 == 0:
            return _NOT_FIRED, f"The {insertion_length}-base insertion keeps the frame of {tx.transcript}."
        if _nmd_predicted(shift_position, tx):
            return _FIRED, (
                f"The {insertion_length}-base insertion shifts the frame of {tx.transcript}, with NMD predicted."
            )
        return _NOT_FIRED, (
            f"The {insertion_length}-base insertion shifts the frame of {tx.transcript}, but NMD isn't predicted "
            f"{NO_NMD_PLACE}."
        )

    if change == "DUP":
        intragenic = tx.tx_start <= start and end <= tx.tx_end
        added = _coding_bases_in(start, end, tx)
        if added == 0:
            return _NOT_FIRED, _outside_coding(noun, extents, tx)
        if not intragenic:
            return _NOT_FIRED, (
                f"The {noun} extends beyond {tx.transcript}, so a complete copy of the transcript remains."
            )
        shift_position = end if tx.strand == "+" else start - 1
        if added % 3 == 0:
            return _NOT_FIRED, (
                f"The tandem duplication adds {added} coding bases to {tx.transcript}, keeping the frame."
            )
        if _nmd_predicted(shift_position, tx):
            return _FIRED, (
                f"The tandem duplication adds {added} coding bases to {tx.transcript}, shifting the frame, "
                "with NMD predicted."
            )
        return _NOT_FIRED, (
            f"The tandem duplication adds {added} coding bases to {tx.transcript}, shifting the frame, "
            f"but NMD isn't predicted {NO_NMD_PLACE}."
        )

    return _NOT_FIRED, ""


def _nmd_predicted(position: int, tx: TranscriptStructure) -> bool:
    """NMD unless the position is in the last exon or the last 50 nt of the penultimate exon.

    An intronic position is assigned to the next exon downstream in transcript order.
    """
    exons = tx.exons
    if len(exons) < 2:
        return False
    index = None
    for exon_index, (exon_start, exon_end) in enumerate(exons):
        if exon_start <= position < exon_end:
            index = exon_index
            break
        downstream = exon_start > position if tx.strand == "+" else exon_end <= position
        if downstream:
            index = exon_index
            break
    if index is None or index == len(exons) - 1:
        return False
    if index == len(exons) - 2:
        exon_start, exon_end = exons[index]
        if exon_start <= position < exon_end:
            remaining = exon_end - position if tx.strand == "+" else position - exon_start + 1
            if remaining <= NMD_PENULTIMATE_EXON_WINDOW:
                return False
    return True


# --- amplification ----------------------------------------------------------------------------


def _amplification(
    sv: StructuralVariant,
    symbol: str,
    tx: TranscriptStructure,
    tumor_codes: frozenset[str] | None,
    tumor_type: str | None,
) -> tuple[str, str]:
    if sv.copy_number is None:
        return _MISSING, "the copy number is unknown"
    if sv.copy_number < AMPLIFICATION_MIN_COPY_NUMBER:
        return _NOT_FIRED, f"Copy number {sv.copy_number:g} is below 5."

    coding = f"{symbol}'s coding sequence ({tx.transcript})"

    def covers(start: int, end: int) -> bool:
        return start <= tx.cds_start and tx.cds_end <= end

    if not covers(sv.start, sv.end):
        if any(covers(start, end) for start, end in _breakpoint_corners(sv)):
            return _UNCERTAIN, f"imprecise breakpoints leave it unclear whether the gain includes all of {coding}"
        return _NOT_FIRED, f"The gain doesn't include all of {coding}."
    if any(not covers(start, end) for start, end in _breakpoint_corners(sv)):
        return _UNCERTAIN, f"imprecise breakpoints leave it unclear whether the gain includes all of {coding}"

    if tumor_type is None:
        return _MISSING, "no tumor type was given for the amplification"
    if tumor_codes is None:
        return _MISSING, f"the Cancer Genome Interpreter catalog doesn't cover {tumor_type}"
    if cgi_lists_amplification(symbol, tumor_codes):
        return _FIRED, (
            f"The gain includes all of {coding}, at copy number {sv.copy_number:g}, and amplification of {symbol} is "
            f"listed as a driver of {tumor_type} in the Cancer Genome Interpreter catalog."
        )
    # Clinicians read these statements: name the catalog in full, and say where the driver isn't listed rather than
    # that it isn't a driver (the catalog is a 2017 download)
    return _NOT_FIRED, (
        f"Amplification of {symbol} isn't listed as a driver of {tumor_type} in the Cancer Genome Interpreter catalog."
    )


# --- Pipeline for one SV -----------------------------------------------------------------------------


GENE_FLANK = 5_000
# Genomics server requests made at once (find-the-gene windows, transcript coordinates)
PARALLEL_REQUESTS = 4  # kept low: more at once can overload the genomics server while the MTB app also uses it
CANCER_GENE_ROLES = {GENE_ROLE_ONCOGENE, GENE_ROLE_TSG, GENE_ROLE_BOTH}
TSG_ROLES = {GENE_ROLE_TSG, GENE_ROLE_BOTH}


def predict_structural_variant(
    sv: StructuralVariant,
    build: GenomeBuild,
    tumor_type: TumorType | None,
) -> list[SvGeneResult]:
    """One result per gene the SV touches, in genomic order.

    Raises GenomicsServerError if the genes, or the transcript coordinates a rule needs, can't be fetched.
    """
    hits = sorted(_find_genes(sv, build), key=lambda hit: (hit.start, hit.symbol))
    roles = {hit.symbol: classify_base_gene_role(hit.symbol) for hit in hits}

    change = effective_change(sv)
    contained = {hit.symbol: _contains_gene(sv, change, hit) for hit in hits}

    # Transcript coordinates only where a rule tested needs them, fetched in parallel
    wanted = [
        hit for hit in hits
        if roles[hit.symbol] in CANCER_GENE_ROLES and _needs_transcript(
            sv, change, contained[hit.symbol],
            roles[hit.symbol] in TSG_ROLES and change in {"DEL", "DUP", "INS", "INV"},
            roles[hit.symbol] in {GENE_ROLE_ONCOGENE, GENE_ROLE_BOTH} and change == "DUP",
        )
    ]
    transcripts: dict[str, TranscriptStructure | None] = {}
    if wanted:
        with ThreadPoolExecutor(max_workers=PARALLEL_REQUESTS) as pool:
            for hit, structure in zip(wanted, pool.map(lambda item: _transcript_structure(item, build), wanted)):
                transcripts[hit.symbol] = structure

    vep_terms, vep_unavailable = _vep_terms(sv, build, hits, roles, transcripts, contained)
    tumor_codes = cgi_tumor_codes(tumor_type)

    results = []
    for hit in hits:
        transcript = transcripts.get(hit.symbol)
        terms = None
        if transcript is not None and hit.symbol in vep_terms:
            terms = vep_terms[hit.symbol].get(transcript.transcript.split(".")[0], [])
        context = GeneContext(
            symbol=hit.symbol,
            role=roles[hit.symbol],
            transcript=transcript,
            vep_terms=terms,
            vep_unavailable=vep_unavailable and roles[hit.symbol] in TSG_ROLES and not contained[hit.symbol],
            contained=contained[hit.symbol],
        )
        result = classify(sv, context, tumor_codes, tumor_type)
        result.hgnc_id = hit.hgnc_id
        results.append(result)
    return results


def _find_genes(sv: StructuralVariant, build: GenomeBuild) -> list[GeneHit]:
    # An inversion's genes include those it flips whole: they're reported as intact
    return find_genes(sv.chromosome, max(sv.start - GENE_FLANK, 0), sv.end + GENE_FLANK, build)


def _contains_gene(sv: StructuralVariant, change: str | None, hit: GeneHit) -> bool:
    """Whether a deletion, duplication or inversion covers the gene and its flanks at every breakpoint window end.

    Then the loss-of-function rule is decided without VEP: a deletion removes the gene's coding sequence (met), a
    duplication leaves a whole copy (not met), and an inversion flips the gene whole without breaking it (not met).
    """
    if change not in {"DEL", "DUP", "INV"}:
        return False
    corners = _breakpoint_corners(sv) or [(sv.start, sv.end)]
    return all(start <= hit.start - GENE_FLANK and hit.end + GENE_FLANK <= end for start, end in corners)


def _needs_transcript(
    sv: StructuralVariant, change: str | None, contained: bool, tests_lof: bool, tests_amplification: bool
) -> bool:
    """Whether a rule tested uses the gene's transcript coordinates.

    The loss-of-function rule does, except for a deletion, duplication or inversion containing the whole gene. The
    amplification rule does only when the copy number is known and at least 5; otherwise it stops before using them.
    """
    lof_needs = tests_lof and not contained
    amplification_needs = (
        tests_amplification and sv.copy_number is not None and sv.copy_number >= AMPLIFICATION_MIN_COPY_NUMBER
    )
    return lof_needs or amplification_needs


def _transcript_structure(hit: GeneHit, build: GenomeBuild) -> TranscriptStructure | None:
    transcript = oncokb_transcript(hit.symbol, build) or (hit.mane_transcripts[0] if hit.mane_transcripts else None)
    if transcript is None:
        return None
    try:
        return get_transcript_structure(transcript, build)
    except GenomicsServerRefusal as exc:
        # The server doesn't have the transcript (e.g. VEGFA NM_001171623 on GRCh37): no coordinates for this gene.
        # Any other GenomicsServerError (the server unavailable after retries) fails the whole request.
        logger.warning("Transcript coordinates unavailable for %s: %s", hit.symbol, exc)
        return None


def _vep_terms(
    sv: StructuralVariant,
    build: GenomeBuild,
    hits: list[GeneHit],
    roles: dict[str, str | None],
    transcripts: dict[str, TranscriptStructure | None],
    contained: dict[str, bool],
) -> tuple[dict[str, dict[str, list[str]]], bool]:
    change = effective_change(sv)
    if change not in {"DEL", "DUP", "INS", "INV"}:
        return {}, False
    lines = []
    for hit in hits:
        # VEP is consulted only when the coordinate check finds no loss of function, which a contained gene settles
        if roles[hit.symbol] not in TSG_ROLES or transcripts.get(hit.symbol) is None or contained[hit.symbol]:
            continue
        if change == "INS":
            start = end = sv.start
        else:
            start = max(sv.start, hit.start - GENE_FLANK)
            end = min(sv.end, hit.end + GENE_FLANK)
        lines.append(build_vep_line(hit.symbol, sv.chromosome, change, start, end))
    if not lines:
        return {}, False
    try:
        return fetch_consequence_terms(lines, build), False
    except VepRegionError as exc:
        logger.warning("VEP unavailable for an SV on chr%s: %s", sv.chromosome, exc)
        return {}, True


# --- FHIR Observation per SV x gene ------------------------------------------------------------------


SV_CLASSIFICATION_DISPLAY = {CLASS_POSSIBLY_ONCOGENIC: "Possibly oncogenic", "vus": "VUS"}
LOINC_SYSTEM = "http://loinc.org"
HGNC_SYSTEM = "http://www.genenames.org/geneId"
# Genomics Reporting IG component codes: gene-studied (molecular-biomarker) and
# reference-sequence-assembly (variant), with LOINC answer list LL1040-6 for the build.
GENE_STUDIED_CODE = Coding(system=LOINC_SYSTEM, code="48018-6", display="Gene studied [ID]")
ASSEMBLY_CODE = Coding(system=LOINC_SYSTEM, code="62374-4", display="Human reference sequence assembly version")
ASSEMBLY_ANSWERS = {
    "GRCh37": Coding(system=LOINC_SYSTEM, code="LA14029-5", display="GRCh37"),
    "GRCh38": Coding(system=LOINC_SYSTEM, code="LA26806-2", display="GRCh38"),
}
# One component per rule (a rule not tested is not met, with the reason): code = the rule; valueBoolean = whether
# it was met; interpretation.text = why. When there isn't enough information to tell, dataAbsentReason replaces
# the value.
RULE_CODES = {
    RULE_LOF: ("tsg-loss-of-function", "Loss of function in a tumor suppressor"),
    RULE_AMPLIFICATION: ("oncogene-amplification", "Amplification of an oncogene"),
}


def _coded_component(code: Coding, value: CodeableConcept) -> ObservationComponent:
    return ObservationComponent(code=CodeableConcept(coding=[code]), valueCodeableConcept=value)


def _rule_component(outcome: RuleOutcome) -> ObservationComponent:
    code, display = RULE_CODES[outcome.rule]
    component = ObservationComponent(code=_build_concept(code=code, display=display, text=display))
    if outcome.outcome == OUTCOME_NOT_ENOUGH_INFORMATION:
        component.dataAbsentReason = CodeableConcept(
            coding=[Coding(system=DATA_ABSENT_REASON_SYSTEM, code="unknown", display="Unknown")],
            text=outcome.statement,
        )
        return component
    component.valueBoolean = outcome.outcome == OUTCOME_MET
    component.interpretation = [CodeableConcept(text=outcome.statement)]
    return component


def _gene_value(symbol: str, hgnc_id: str | None) -> CodeableConcept:
    if hgnc_id is None:
        return CodeableConcept(text=symbol)
    return CodeableConcept(coding=[Coding(system=HGNC_SYSTEM, code=hgnc_id, display=symbol)])


def build_sv_observation(
    result: SvGeneResult,
    submitted_row: str,
    build: GenomeBuild,
    tumor_type: TumorType | None,
) -> OncogenicityObservation:
    components = [
        _coded_component(GENE_STUDIED_CODE, _gene_value(result.gene, result.hgnc_id)),
        _coded_component(ASSEMBLY_CODE, CodeableConcept(coding=[ASSEMBLY_ANSWERS[build]])),
    ]
    components.extend(_rule_component(outcome) for outcome in result.outcomes)

    extensions = [Extension(url=SUBMITTED_VARIANT_EXTENSION_URL, valueString=submitted_row)]
    if tumor_type is not None:
        extensions.append(Extension(url=TUMOR_TYPE_EXTENSION_URL, valueString=tumor_type))

    display = SV_CLASSIFICATION_DISPLAY[result.classification]
    return OncogenicityObservation(
        issued=datetime.now(timezone.utc).replace(microsecond=0).isoformat().replace("+00:00", "Z"),
        code=_build_concept(
            code="sv-oncogenicity-prediction",
            display="Structural variant oncogenicity prediction",
            text="Structural variant oncogenicity prediction",
        ),
        method=_build_method(),
        interpretation=[_build_concept(code=result.classification, display=display, text=result.text)],
        extension=extensions,
        note=[Annotation(text=PROTOTYPE_DISCLAIMER)],
        component=components,
    )
