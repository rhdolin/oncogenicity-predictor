# Oncogenicity Predictor Architecture Notes

## Current Direction

- Framework: FastAPI
- Deployment target: Render
- Public contract: single-variant `GET` endpoints and batch `POST`
- Current response format: `GET /annotateVariant` returns internal `AnnotatedVariant`; `GET /summarizeEvidence` returns the internal evidence summary; `GET /predictOncogenicity` returns a FHIR `Bundle` holding one prediction `Observation`; `POST /predictOncogenicity` returns a FHIR `Bundle` containing one prediction `Observation` per input variant; `GET` and `POST /predictSVOncogenicity` return a FHIR `Bundle` with one `Observation` per structural variant and gene
- Target client-facing prediction payload: FHIR Observation content built from evidence summary plus final score/classification, without embedding internal `AnnotatedVariant` or `NormalizedVariant` objects
- Scope: deterministic service implementation of the scoring approach described in https://pmc.ncbi.nlm.nih.gov/articles/PMC9081216/

## High-Level Flow

1. Validate incoming variant input: HGVS or SPDI, on an `NC_` or `NM_` reference sequence.
2. If the input is SPDI, translate it to HGVS through NCBI Variation Services.
3. Submit the HGVS variant to ClinGen for normalization.
4. Reject malformed, untranslatable, or unnormalizable variants with a structured error response instead of creating a `NormalizedVariant`.
5. Use the normalized variant to collect annotations from VEP.
6. Run evidence pipelines.
7. Combine evidence into a final oncogenicity score.
8. Format the result and supporting evidence as FHIR.

## Current Implementation Slice

- The deployed API has already been validated on Render.
- The current non-stub implementation slice is variant normalization, first-pass annotation, the population, computational, hotspot, predictive, OM1, OP2, and functional evidence pipelines, plus final score aggregation, interaction suppression, and compact FHIR Observation rendering.
- `GET /annotateVariant` returns the internal annotation-layer result, `GET /summarizeEvidence` returns the raw evidence summary before FHIR mapping, `GET /predictOncogenicity` returns a FHIR `Bundle` holding one prediction `Observation`, and `POST /predictOncogenicity` returns a FHIR `Bundle` of prediction `Observation` resources.
- Submitted variants may be provided in HGVS or SPDI format; the format is detected automatically (SPDI is `sequence:position:deletion:insertion`, so it has three colons where HGVS has one).
- For both formats, the reference sequence must be an `NC_` or `NM_` accession. Other prefixes are rejected before any external call is made.
- SPDI input is translated to HGVS through the NCBI Variation Services `GET /spdi/{spdi}/hgvs` endpoint before ClinGen normalization. NCBI asks clients to limit requests to 1 per second, so these calls are paced in-process to at most one per second. NCBI error messages are passed through in the HTTP 400 response.
- The route layer calls orchestration entrypoints. The annotation-only flow delegates to the variant normalizer (NCBI SPDI translation when needed, then ClinGen) and then the VEP-backed variant annotator, while the prediction flow continues through evidence building, score aggregation, and FHIR Observation mapping.
- `canonical_b37` is currently populated only from a transcript allele that has a `genomeAlignments` entry for `GRCh37`, using the first primary `NM_` HGVS string from that transcript.
- `representative_transcript_hgvs` is currently populated from the best available NCBI RefSeq transcript in this order: `mane_select_b38`, then `canonical_b37`, then the first `NM_` transcript returned by ClinGen.
- `mane_select_b38` is populated from ClinGen when available; if ClinGen does not provide MANE Select, the annotation step can backfill it from VEP `hgvsc` on the MANE-marked RefSeq transcript row and mark `mane_select_b38_source` as `vep`.
- Coordinate normalization currently emits `chrM` for mitochondrial variants, and uses `23` for X plus `24` for Y in `chrom_num`.
- The VEP query strategy is intentionally narrow: try `genomic_hgvs.GRCh38` first, then `transcript_hgvs.mane_select_b38`, and stop there (each form retried on transient failures).

## Current AnnotatedVariant Slice

- `normalizedVariant` embeds the current internal normalization model without renaming its fields.
- `annotationStatus` is currently `complete` or `failed`.
- `annotationError` is present when VEP annotation fails and captures the source, message, attempted query forms, and `failures`: per query form, the cause (`HTTP <status>` with VEP's error text where given, timeout, or network error), `httpStatus`, and number of `attempts`.
- Each VEP query form is retried on timeouts, network errors, 429, and 5xx, honoring `Retry-After` and otherwise backing off linearly. Other statuses (e.g. 400 for an HGVS form VEP cannot parse) move on to the next query form without retrying. A request times out after 60 seconds (an uncached request with the plugins takes 12–23 s). Settings: `VEP_MAX_RETRIES` (default 1), `VEP_RETRY_DELAY_SECONDS` (default 1.0), and optional pacing via `VEP_MIN_REQUEST_INTERVAL_SECONDS` (default 0, off), mirroring the `NCBI_*` settings used for ClinVar.
- `basicAnnotation.mostSevereConsequence` comes from VEP `most_severe_consequence`.
- `basicAnnotation.transcriptConsequences` keeps only RefSeq transcript rows whose `transcript_id` starts with `NM_`.
- Each retained transcript consequence currently includes `transcriptRefSeq`, `consequenceTerms`, `proteinStart`, `proteinEnd`, `aminoAcids`, `proteinHgvs`, `proteinEventType`, `rawProteinHgvs`, and `isManeSelect`.
- `basicAnnotation.population` collapses co-located allele frequencies into `maxSubpopulationAf`, `maxSubpopulationLabel`, `maxOverallAf`, and `maxOverallLabel`.
- `computationalAnnotation` is intentionally lean and currently includes `cadd` (from the VEP CADD plugin only, `CADD=1`, with its `source`; never from dbNSFP's same-named fields), `phyloP100wayVertebrate`, `fathmmXfCoding`, and `spliceAi` (SpliceAI delta scores from VEP's `SpliceAI=1` option, taken from the MANE Select row first).
- On annotation failure, the API still returns `AnnotatedVariant` with `normalizedVariant` populated, `annotationStatus="failed"`, `annotationError` populated, and both annotation sections set to `null`.

## Evidence Pipelines

- Population data: Ensembl VEP co-located variant frequencies from gnomAD exomes (`gnomade*`) and gnomAD genomes (`gnomadg*`)
- Functional data: retained local ClinMAVE per-gene CSV exports, stored gzip-compressed, plus a supplement of genes ClinMAVE does not yet cover, and an assay-scope table recording what each study's results may be used for
- OM1 domain data: curated local ClinGen-derived MANE-anchored CSV intervals
- Predictive data: VEP, ClinVar (live E-utilities), and a local CIViC oncogenicity assertion snapshot
- Cancer hotspots: the Cancer Hotspots workbook, a cBioPortal supplement (higher count wins, `OM3`/`OS3` only), and a TERT promoter non-coding table
- Computational evidence: broad `OP1` support from high `CADD` or a SpliceAI-predicted splicing effect, plus missense-only `SBP1` benign concordance with `FATHMM-XF`

Functional evidence uses exact MANE transcript HGVS matching against ClinMAVE `Identifier` values after local normalization of the ClinMAVE identifier string, with a protein-level fallback for missense variants (same amino-acid change on the same transcript accession). A lazy in-memory per-gene cache is used so the service reads one compressed ClinMAVE CSV on first use rather than preloading the full retained panel at startup.

Matched rows are then filtered through `data/clinmave_assay_scope.csv` before any rule fires. A ClinMAVE row records what a variant did *in the assay that study ran*, which is not the same as bearing on oncogenicity: a gene scored `Functionally normal` in a drug-resistance screen is not thereby benign. The table records, per publication and optionally per gene and per phenotype, whether gain-of-function, loss-of-function and functionally-normal results may each count; resolution is most-specific-wins and a publication absent from the table admits everything. The judgements and their rationale are in `functional-data-design.md`.

Genes the public ClinMAVE release does not cover are held in a second cache, `data/clinmave_supplement/`, built by `app/services/utilities/clinmave_supplement_builder.py` from source files in `data/clinmave_supplement/source/` and written in the ClinMAVE export schema. It is separate because the ClinMAVE downloader deletes anything in `data/clinmave/` whose gene is not in the ClinMAVE panel. Both directories are indexed for a gene present in both.

Supplement rows are additionally indexed by GRCh38 coordinate, and that index is consulted whenever the transcript key cannot reach a row. Without it the supplement's non-coding rows are unreachable: a TERT promoter variant resolves to no gene symbol and no MANE coding HGVS, so the lane would stop before matching. The main cache is coding and needs no such index.

The retained ClinMAVE gene panel is every ClinMAVE gene with an OncoKB Cancer Gene List role (`ONCOGENE`, `TSG`, or `ONCOGENE_AND_TSG`): currently 202 genes. `data/clinmave/download-manifest.csv` lists the panel genes with per-gene snapshot dates and checksums, and `data/clinmave/SOURCE.md` records the panel rule and provenance. Both are generated by the ClinMAVE downloader.

Curated data sources keep a manifest next to their data (`<file>.manifest.json`, or `download-manifest.csv` plus `SOURCE.md` for ClinMAVE) with source URL, snapshot date, source version where available, and checksum. The download and build utilities live in `app/services/utilities/` and only rewrite data whose content changed, so a refresh with no new data leaves the repository unchanged. The README lists them. `app/services/utilities/refresh_data.py` runs all automatically downloadable sources and summarizes what changed, with before/after sizes. Each downloader validates new data before writing it (`check_required_columns` and `check_row_count` in `data_manifest.py`: expected columns present, not empty, at most 20% fewer rows than the previous snapshot); on failure the previous data is kept and the source is reported as failed; the monthly workflow `.github/workflows/data-refresh.yml` runs it and opens a pull request for review when data changed. At runtime, `app/services/data_snapshots.py` reads the manifests of the sources used for scoring; `GET /health` reports them, and each evidence lane that consults curated data records them in `matchedData.dataSnapshots`.

Prediction and evidence-summary endpoints now also accept an optional `tumorType` input for context-dependent evidence logic. Current concrete uses are `GATA3`, which can resolve to oncogene or tumor suppressor gene behavior depending on tumor type, and `OP2`, which uses a small curated rules table in `data/op2_rules.csv` with optional MANE protein HGVS matching.

OM1 uses `data/om1_clingen_domains_seed.csv` as a local ClinGen-derived runtime table. The current implementation only operationalizes rows marked `rowStatus=ready`, requires a MANE Select transcript consequence, and matches localized protein residue positions or spans against curated domain intervals.

Final scoring currently applies deterministic interaction suppression (e.g. suppress OS3 if OS1; suppress OM2 if OVs1) before summing scores. Suppressed evidence remains visible in the internal summary with `status="suppressed"` and a top-level `suppressionReason`, but only `applied` evidence contributes to the final `overallScore` and final classification.

The detailed rule specification for these pipelines and the final score layer lives in `docs/evidence-and-scoring.md`.

Client-facing prediction responses should surface any needed provenance through the evidence summary itself rather than by embedding internal normalization or annotation models.

## Design Principles

- Normalize once, early, and keep a canonical internal variant representation.
- Keep source-specific client code separate from evidence interpretation.
- Keep scoring separate from HTTP and from the dedicated FHIR serialization layer.
- Treat partial evidence availability as a normal case rather than a fatal error.
- Preserve provenance for evidence and final scoring decisions.
- Only instantiate `NormalizedVariant` on successful normalization.

## Evaluation Plan

- Evaluation does not need to be surfaced through the public API.
- Evaluation is implemented as a local Python script rather than an HTTP-driven workflow.
- The selected reference set lives at `evaluation/variantLists/variantList.csv`, retains the legacy `variant`, `gene`, `source`, `classification`, `points`, `criteria`, and `comments` field names, adds `referenceDetailLevel`, and supports both fully specified rows and category-only rows. When present, `points` are canonical integers and `criteria` are JSON-list values.
- The larger source pool lives at `evaluation/variantLists/variantListMaster.csv`, uses the same mixed-detail schema, and preserves category-only source rows by marking them with `referenceDetailLevel = category_only`, leaving `points` plus `criteria` blank, and carrying the original free-text criteria note in `comments`.
- The evaluation script builds the internal summary first, stores that exact `/summarizeEvidence`-style JSON as `evidenceSummary`, then derives the clinician-facing FHIR Observation and flattens that into one comparison row per input variant.
- The flattened predictions are written to `evaluation/output/oncogenicityPredictions.csv` with `reference*` and `predicted*` columns plus `predictionUnavailable`.
- Metrics are written to two separate CSVs: `evaluation/output/metrics-category-based.csv` for overall classification concordance, and `evaluation/output/metrics-score-based.csv` for exact criteria-set agreement and per-swimlane score agreement.
- Category-only rows still participate in classification concordance. Rows without reference scores are excluded from score concordance, and rows without reference criteria are excluded from criteria and swimlane concordance.
- Rows with `predictionUnavailable = true` are excluded from concordance metrics and counted separately.


## Current Evaluation Structure

```text
oncogenicity-predictor/
├── evaluation/
│   ├── variantLists/
│   │   ├── variantList.csv
│   │   └── variantListMaster.csv
│   ├── output/
│   │   ├── oncogenicityPredictions.csv
│   │   ├── metrics-category-based.csv
│   │   └── metrics-score-based.csv
│   └── runEvaluation.py
```


## NormalizedVariant Shape

The current internal normalization target is intentionally permissive.

- Required: `submitted_variant`
- Required: `normalization.source`
- Required: `normalization.queried_variant`
- Optional: `identifiers.caid`
- Optional: `geneSymbol`
- Optional: `geneNCBI_id`
- Optional: all genomic, transcript, protein, and coordinate representations
- Optional: `protein.civic_profile_name`, which is currently computed locally from `geneSymbol` plus the derived protein short name
- Optional: `transcript_hgvs.mane_select_b38_source`, currently `clingen` or `vep` when `mane_select_b38` is populated

Notes:

- The current implementation assumes successful normalization returns a `NormalizedVariant`; malformed, unsupported, untranslatable, or unnormalizable input returns an error instead.
- `submitted_variant` is always the string exactly as submitted, HGVS or SPDI. `normalization.queried_variant` is the HGVS string sent to ClinGen: the submitted string for HGVS input, or the NCBI-translated HGVS for SPDI input.
- Normalized genomic, transcript, and protein fields are populated only from NCBI RefSeq accessions: `NC_`, `NM_`, and `NP_`.
- `representative_transcript_hgvs` is available as a practical fallback when MANE and canonical transcript fields are absent.

## Current Public Response Shape

- `GET /annotateVariant` currently returns `AnnotatedVariant`.
- `GET /annotateVariant` is the explicit annotation-oriented single-variant endpoint.
- `GET /summarizeEvidence` currently returns `OncogenicityPredictionSummary`, which also echoes `algorithmVersion`, the supplied `tumorType` (or `null`), and `annotationError` (or `null`).
- The algorithm version is defined once in `app/version.py` (`ALGORITHM_VERSION`) and used by the FastAPI/OpenAPI version, FHIR `Observation.method` (`coding[0].version` and `text`), the summary's `algorithmVersion`, and the `/` and `/health` responses. It changes only when a version is released; between releases the code reports the last release.
- Prediction endpoints currently return FHIR Observation-style objects, always in a Bundle, each with `issued`, a custom extension carrying the submitted variant string exactly as provided (HGVS or SPDI), a `tumor-type` extension when `tumorType` was supplied, a versioned `method`, an overall score, a final classification, and only the score-contributing evidence components.
- Batch prediction requests return a FHIR bundle with a list of FHIR observations, one per variant.
- Prediction success/failure is currently expressed through the internal summary surface rather than by embedding the internal annotation result into the clinician-facing FHIR output.
- FHIR rendering currently lives in `app/services/fhir/observation_builder.py` and is intentionally lightweight rather than profile-complete.

## Structural Variant Flow

Structural variants take a separate path, all in `app/services/sv_oncogenicity.py`; it shares only gene roles, the VEP retry and pacing settings, and the Observation helpers with the simple-variant pipeline.

1. Validate every VCF row of the request (8 fixed columns; supported SV type, chromosome and INFO values) before any network call; anything invalid is HTTP 400.
2. Find the genes the SV touches with the genomics server's `find-the-gene` on the SV ± 5 kb (for an inversion, the whole inverted segment, so that genes it flips whole are reported as intact), in windows of at most 10 Mb, since one call over a chromosome arm times out at Heroku's 30-second limit. The chromosome's NC_ accession comes from `get-feature-coordinates?chromosome=`.
3. Look up each gene's OncoKB role. A non-cancer gene is VUS with no further calls.
4. For each cancer gene whose rules need it, take the transcript (OncoKB RefSeq for the build, else the gene's MANE transcript) and get its coding start/end, strand and exons from `get-feature-coordinates?transcript=`; these lookups run in parallel, at most 4 at a time. A transcript whose coding start or end doesn't fall inside one of its exons isn't used, since some coding starts on the genomics server have been wrong; the rules that need it then give not enough information. A deletion, duplication or inversion containing a tumor suppressor whole needs no transcript.
5. For tumor suppressors, call Ensembl VEP's region endpoint once per SV, with the SV clipped to each gene ± 5 kb as a symbolic VCF line (the gene symbol in the ID column). If VEP fails after retries, the coordinate checks still run.
6. Apply the rules (see `docs/evidence-and-scoring.md`) and build one Observation per SV and gene.

The genomics server's base URL is set with `GENOMICS_SERVER_URL` (default `https://fhir-gen-ops.herokuapp.com`); its calls are retried on timeouts, network errors, 429 and 5xx, up to 3 times, after 2, 5 and 10 seconds, so that a busy server has time to catch up. At most 4 calls run at a time. If, after retries, it can't find the genes or give the transcript coordinates a rule needs, the request returns HTTP 502 rather than a prediction. A transcript the server refuses (HTTP 400, e.g. one it doesn't have) isn't a failure: that gene has no coordinates. A `GET /predictSVOncogenicity` carries the VCF row in its query string, so `app/main.py` adds a filter to uvicorn's access log that drops that query string.

Deferred caveats worth future implementation are currently documented in the evidence-and-scoring spec rather than automated. More broadly, the algorithm intentionally leaves many disease-specific, gene-specific, and expert-panel-specific caveats unimplemented in favor of a smaller reproducible automated core. The highest-value deferred items remain `OVS1` splice and 3' end nuance, splicing-aware suppression of protein-level criteria, hotspot caution for truncating-driven hotspots, functional evidence downgrading, hereditary predisposition population-threshold overrides, and other expert-panel exception logic.
