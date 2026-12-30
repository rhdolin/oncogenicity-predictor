# Oncogenicity Predictor

This project predicts the oncogenicity of genomic variants and reports the result using the ClinGen/CGC/VICC oncogenicity framework described at https://pmc.ncbi.nlm.nih.gov/articles/PMC9081216/.

This repository contains a minimal FastAPI service that accepts HGVS or SPDI variants, normalizes and annotates them, evaluates the currently implemented evidence pipelines, and returns an initial FHIR Observation-style oncogenicity prediction. A separate endpoint classifies structural variants (see [Structural Variants](#structural-variants)).

The live API can be explored and tested directly at https://oncogenicity-predictor.onrender.com/docs.

## Documentation

- [docs/evidence-and-scoring.md](docs/evidence-and-scoring.md): current evidence rule logic, data dependencies, and scoring semantics
- [docs/architecture-notes.md](docs/architecture-notes.md): current system architecture, flow, and implementation notes
- [docs/evaluation.md](docs/evaluation.md): evaluation workflow that compares the prediction output against a curated reference set.
- [CHANGELOG.md](CHANGELOG.md): changes by version, with scoring changes listed separately. Versions follow semantic versioning keyed to scoring behaviour (major: any change that can alter a score or classification; minor: output additions and curated-data refreshes; patch: fixes and docs). The running version is reported by `GET /health` and in each FHIR Observation's `method.coding[0].version`.

## Endpoints

- `GET /`
- `GET /health`
- `GET /annotateVariant?variant=NM_004119.3%3Ac.2073T%3EG`
- `GET /summarizeEvidence?variant=NM_004119.3%3Ac.2073T%3EG[&tumorType=Breast%20Cancer]`
- `GET /predictOncogenicity?variant=NM_004119.3%3Ac.2073T%3EG[&tumorType=Breast%20Cancer]`
- `GET /predictOncogenicity?variant=NC_000013.11%3A28027221%3AA%3AC` (SPDI input)
- `POST /predictOncogenicity`
- `GET /predictSVOncogenicity?build=GRCh38&vcf=chr5%20112750000%20.%20T%20%3CDEL%3E%20.%20PASS%20SVTYPE%3DDEL%3BEND%3D112800000%3BCN%3D0[&tumorType=Colorectal%20Cancer]`
- `POST /predictSVOncogenicity`
- `GET /docs`

The current `GET /annotateVariant` endpoint accepts a single variant in HGVS or SPDI format, normalizes it through ClinGen, annotates it through Ensembl VEP, and returns the internal `AnnotatedVariant` JSON shape.
The current `GET /summarizeEvidence` endpoint accepts a single variant in HGVS or SPDI format and returns the raw evidence summary JSON before FHIR Observation mapping. It also accepts an optional `tumorType` query parameter used by context-dependent evidence rules; the summary echoes it as `tumorType`, along with the `algorithmVersion` that produced the result. If no evidence lanes are evaluable, the summary returns a top-level `dataAbsentReason` plus a `predictionStatement`, and omits final score/classification.
The current `GET /predictOncogenicity` endpoint accepts a single variant in HGVS or SPDI format, normalizes it through ClinGen, annotates it through Ensembl VEP, evaluates the currently implemented evidence pipelines, and returns a FHIR `Bundle` holding one Observation-style prediction object (`entry[0].resource`) with final classification when available plus only score-contributing evidence components. If no evidence lanes are evaluable, the FHIR Observation instead uses a top-level `dataAbsentReason`. It also accepts an optional `tumorType` query parameter used by context-dependent evidence rules.
The current `POST /predictOncogenicity` endpoint accepts a list of variants in HGVS or SPDI format, which may be mixed within one request, and returns a FHIR `Bundle` containing one `Observation` resource per input variant. It also accepts an optional top-level `tumorType` field applied to every variant in the batch.
If VEP annotation fails for a variant, the prediction endpoints still return an in-band observation rather than failing the whole request, but the clinician-facing FHIR component list remains compact and may therefore be empty, with a top-level `dataAbsentReason` describing the unavailable overall prediction. The full audit surface lives in `GET /summarizeEvidence`, whose `annotationError` field records why each VEP query form failed. VEP calls are retried on timeouts, network errors, 429, and 5xx (honoring `Retry-After`); see `docs/architecture-notes.md` for the `VEP_*` settings.
Normalization failures are different: if a variant is rejected, cannot be translated from SPDI, or cannot be normalized by ClinGen, the endpoint returns HTTP 400 with an error message, and for `POST /predictOncogenicity` that fails the whole batch.

## Structural Variants

`GET /predictSVOncogenicity` (one SV) and `POST /predictSVOncogenicity` (several SVs) classify a structural variant's effect on each gene it touches as **Possibly oncogenic** or **VUS**, with the reason. These labels and rules are this project's own, built from published pieces ([Horak 2022](https://pubmed.ncbi.nlm.nih.gov/35101336/) OVS1, [Abou Tayoun 2018](https://pubmed.ncbi.nlm.nih.gov/30192042/) PVS1, [Riggs 2020](https://pubmed.ncbi.nlm.nih.gov/31690835/), [CGI](https://www.cancergenomeinterpreter.org/2021/genes), [PCGR thresholds](https://sigven.github.io/pcgr/articles/running.html#somatic-copy-number-variant-class-thresholds)), and are not validated. The rules are in [docs/evidence-and-scoring.md](docs/evidence-and-scoring.md#structural-variant-rules).

- **GET parameters:** `build` (`GRCh37` or `GRCh38`), `vcf` (one VCF row), optional `tumorType` (needed for the amplification rule).
- **POST body:** `{"build": "GRCh38", "tumorType": "Colorectal Cancer", "vcf": ["<row>", ...]}`.
- **VCF rows** are pasted unchanged: exactly these 8 columns, in this order, separated by tabs or spaces:
  1. `CHROM`: 1-22, X or Y, with or without `chr`
  2. `POS`
  3. `ID` (not used by the rules; echoed back with the row)
  4. `REF`
  5. `ALT`: not used, except for an insertion without `SVLEN`, where the `REF` base followed by the inserted bases gives the inserted length
  6. `QUAL` (not used)
  7. `FILTER` (not used)
  8. `INFO`: `SVTYPE` (required); `END` (required for DEL, DUP, INV, CNV); `CN` (required for CNV); optional `SVLEN` (insertion length), `CIPOS`, `CIEND` (breakpoint confidence intervals); other INFO fields are ignored

  The SV type comes from `INFO/SVTYPE`, which every row must have (it is what marks a row as a structural variant); `ALT` is not checked. Copy number comes from `INFO/CN`, the inserted length from `INFO/SVLEN` (or, without it, a literal `ALT`), and breakpoint confidence intervals from `INFO/CIPOS` and `INFO/CIEND`. FORMAT and sample columns, breakend (BND) rows and chrM are refused. The rules don't use the `ID` column; it is echoed back with the row, so a POST caller can match each Observation to its row, but never logged: the server's access log drops the query string of this GET.
- **Validation:** the whole request is checked before any work. Anything invalid returns HTTP 400 naming the problem; in a POST, one invalid row fails the whole request and the message lists every invalid row.
- **Output:** a FHIR `Bundle` with one Observation per SV and gene: the classification (`possibly-oncogenic` or `vus`) with the reason as text, the gene (`gene-studied` component, LOINC 48018-6, coded with its HGNC ID), the genome build (`reference-sequence-assembly` component, LOINC 62374-4, coded LA14029-5 GRCh37 or LA26806-2 GRCh38), one component per rule, for every gene (code `tsg-loss-of-function` or `oncogene-amplification` in the temporary code system; `valueBoolean` true when the rule was met, false when not, including when the rule doesn't apply to the gene or the change; `interpretation.text` says why; when there wasn't enough information to tell, `dataAbsentReason` instead of a value), the row as submitted (`submitted-variant` extension, as for simple variants), the tumor type, and `method` with the algorithm version.
- **Services used:** the genomics server (`https://fhir-gen-ops.herokuapp.com`, set with `GENOMICS_SERVER_URL`) for genes and transcript coordinates, and Ensembl VEP's region endpoint. If the genomics server can't be reached for the genes, or for the transcript coordinates a rule needs, the endpoint returns HTTP 502; a transcript the server doesn't have leaves only that gene without coordinates.

The amplification rule uses the Cancer Genome Interpreter catalog of cancer genes (`data/cgi_cancer_genes_upon_mutations_or_CNAs.tsv` and `data/cgi_cancer_acronyms.tsv`, dated 10 May 2017, stored unmodified with manifests), licensed under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/): non-commercial use only, with attribution to the Cancer Genome Interpreter (Tamborero et al., Genome Med 2018;10:25). The CGI codes for each tumor type are in `data/cgi_tumor_types.csv`. Replace the catalog when CGI sends a newer list.

## Variant Input

Submitted variants may be provided in either of two formats. The format is detected automatically.

- HGVS, for example `NM_004119.3:c.2073T>G` or `NC_000013.11:g.28027222A>C`
- SPDI (`sequence:position:deletion:insertion`, with a 0-based position), for example `NC_000013.11:28027221:A:C`

In both formats the reference sequence must be an NCBI RefSeq chromosome (`NC_`) or transcript (`NM_`) accession. Other reference sequences, such as `NP_`, `NG_`, or Ensembl `ENST` accessions, are rejected with HTTP 400.

SPDI input is first translated to HGVS through the NCBI Variation Services `GET /spdi/{spdi}/hgvs` endpoint (https://api.ncbi.nlm.nih.gov/variation/v0/), and the returned HGVS is then sent to ClinGen. NCBI asks clients to send at most 1 request per second, so the service paces SPDI translation calls accordingly; large SPDI batches therefore take at least one second per SPDI variant. HGVS input does not call NCBI Variation Services. NCBI error messages, such as a mismatch between the asserted and actual reference allele, are passed through in the HTTP 400 response.

The submitted string is preserved as-is in `normalizedVariant.submitted_variant` and in the FHIR submitted-variant extension, while `normalizedVariant.normalization.queried_variant` records the HGVS string actually sent to ClinGen.

## Local Run

```bash
source .venv/bin/activate
pip install -r requirements.txt
uvicorn app.main:app --reload
```

Then open `http://127.0.0.1:8000/docs`.

## Evaluation

The repository also includes a local evaluation workflow under `evaluation/`.

- `evaluation/variantLists/variantList.csv`: selected reference set used for evaluation
- `evaluation/variantLists/variantListMaster.csv`: larger reference-set source pool
- `evaluation/runEvaluation.py`: single local script that runs the predictor, flattens FHIR output into `oncogenicityPredictions.csv`, stores the exact `/summarizeEvidence`-style JSON in `evidenceSummary`, and writes the two metric CSVs

Run it from the repository root:

```bash
source .venv/bin/activate
python evaluation/runEvaluation.py
```

It overwrites these stable output targets:

- `evaluation/output/oncogenicityPredictions.csv`
- `evaluation/output/metrics-category-based.csv`
- `evaluation/output/metrics-score-based.csv`

`variantList.csv` is the canonical evaluation input. Fully specified rows use integer `points` values plus JSON-list `criteria` values, but category-only rows are also allowed when a source provides only the final classification. Those rows leave `points` and `criteria` blank, preserve any legacy free-text note in `comments`, still participate in category-based evaluation, and are excluded from score- and criteria-based calculations. `variantListMaster.csv` uses the same mixed-detail schema, with `referenceDetailLevel` distinguishing fully specified rows from category-only rows.

`oncogenicityPredictions.csv` keeps one row per variant from `variantList.csv` and includes the original reference-set columns translated into `reference*` fields, final FHIR-derived `predicted*` fields, a boolean `predictionUnavailable`, and the full internal `evidenceSummary` JSON for discrepancy review.

## Render Deployment

This project includes a minimal `render.yaml` blueprint.

Render will:

- install dependencies with `pip install -r requirements.txt`
- start the API with `uvicorn app.main:app --host 0.0.0.0 --port $PORT`
- check service health at `/health`, which also reports the algorithm version and the snapshot date of each curated data source

After deployment, the interactive API docs should be available at `/docs` on the Render URL, currently https://oncogenicity-predictor.onrender.com/docs.

## Current Scope

This is an incremental implementation.

- Current behavior: HGVS and SPDI input, NCBI-backed SPDI-to-HGVS translation, ClinGen-backed normalization, Ensembl VEP annotation (with CADD and SpliceAI), population, computational, hotspot, predictive (ClinVar and CIViC), OM1, OP2, and ClinMAVE-backed functional evidence scoring, prediction output as FHIR Observations (a Bundle from every prediction endpoint), and structural-variant classification
- Planned later behavior: additional evidence pipelines and further scoring refinements

The current rule set is deliberately narrower than mature manual-curation frameworks. Many disease-specific, gene-specific, and expert-panel-specific caveats and special cases are still documented limitations rather than automated logic.

The current annotation payload from `GET /annotateVariant` includes:

- `normalizedVariant`, embedding the internal `NormalizedVariant`
- `annotationStatus` and `annotationError` for uniform success/failure reporting
- `basicAnnotation.mostSevereConsequence`
- RefSeq-only `basicAnnotation.transcriptConsequences`
- summarized `basicAnnotation.population`
- `computationalAnnotation.cadd`
- `computationalAnnotation.phyloP100wayVertebrate`
- `computationalAnnotation.fathmmXfCoding`
- `computationalAnnotation.spliceAi` (SpliceAI delta scores `dsAg`, `dsAl`, `dsDg`, `dsDl` and `maxDeltaScore`, when VEP provides them)

The embedded normalized payload can include:

- `geneSymbol`
- `geneNCBI_id`
- RefSeq-backed genomic, transcript, protein, and coordinate representations

Current annotation behavior includes:

- VEP query order: `genomic_hgvs.GRCh38`, then `transcript_hgvs.mane_select_b38`
- no additional VEP fallback after those two query forms (each is retried on timeouts, network errors, 429, and 5xx)
- backfilling `transcript_hgvs.mane_select_b38` from VEP when ClinGen does not provide MANE Select but VEP does

The current single-variant prediction from `GET /predictOncogenicity` is a FHIR `Bundle` (`type` `collection`, `total` 1) holding one Observation, which includes:

- top-level `Observation.issued` for the prediction timestamp
- top-level `Observation.extension` carrying the submitted variant string exactly as provided (HGVS or SPDI), plus a `tumor-type` extension (`https://oncogenicity-predictor.example/fhir/StructureDefinition/tumor-type`, `valueString`) when `tumorType` was supplied
- top-level `Observation.method`: `coding[0]` identifies the algorithm (`code` `oncogenicity-predictor`) and carries its version in `coding[0].version` (e.g. `2.0.0`); `text` is a human-readable form such as `OncogenicityPredictor v2.0.0 (https://github.com/rhdolin/oncogenicity-predictor)`. Clients should read the version from `coding[0].version`, not parse the text
- top-level `Observation.valueInteger` for the overall score when available
- top-level `Observation.interpretation` for the final classification when available
- top-level `Observation.dataAbsentReason` when the overall prediction is unavailable
- one `component` per score-contributing applied evidence lane
- pipeline `component.valueInteger` for included pipeline scores
- pipeline `component.interpretation` for evidence code plus short evidence statement

The current batch prediction payload from `POST /predictOncogenicity` includes:

- top-level `Bundle.resourceType = "Bundle"`
- top-level `Bundle.type = "collection"`
- top-level `Bundle.total` for the number of returned prediction resources
- one `entry.resource` per input variant, where each resource is the same FHIR `Observation` shape returned by `GET /predictOncogenicity`

Current functional evidence behavior includes:

- local ClinMAVE-backed lookup from gzip-compressed per-gene exports, `data/clinmave/variants.<GENE>.csv.gz`, plus a supplement of genes ClinMAVE does not yet cover, `data/clinmave_supplement/variants.<GENE>.csv.gz`
- lazy per-gene CSV loading with in-process caching on first use
- exact transcript-HGVS matching against `normalizedVariant.transcript_hgvs.mane_select_b38`, then, for missense variants with no exact match, a protein-level fallback on the same amino-acid change and transcript accession, then a GRCh38 coordinate fallback against the supplement, which is how non-coding variants such as TERT promoter variants are reached at all
- `OS2` for oncogene plus gain-of-function and tumor suppressor gene plus loss-of-function
- `SBS2` score `-4` for functionally normal variants in resolved oncogene or tumor suppressor gene contexts
- `SBS2` score `-4` for a nonsense or frameshift variant in an oncogene with a loss-of-function result: a truncated protein cannot be constitutively activating
- score `0` with `applied` status for other opposite-direction abnormal functional results, such as a missense loss-of-function in an oncogene
- score `0` with `applied` status when ClinMAVE contains conflicting functional classifications for the matched variant
- exclusion of results whose assay readout does not bear on oncogenicity, per `data/clinmave_assay_scope.csv`: a drug-resistance screen calling a variant functionally normal is not evidence that it is benign. The table is keyed by publication, optionally narrowed by gene and phenotype, and says for each whether gain-of-function, loss-of-function and functionally-normal results may count. A publication absent from the table has every result counted, as before
- `not_available` when ClinMAVE does not provide usable evidence for the queried gene, variant, or tumor-type context
- optional `tumorType` support on evidence and prediction endpoints for context-dependent genes such as `GATA3`

The retained ClinMAVE gene panel is every ClinMAVE gene with an OncoKB Cancer Gene List role (`ONCOGENE`, `TSG`, or `ONCOGENE_AND_TSG`): currently 202 genes. `data/clinmave/download-manifest.csv` lists the panel genes with per-gene snapshot dates and checksums, and `data/clinmave/SOURCE.md` records the panel rule and provenance, including the PubMed IDs in the snapshot, which should be diffed on every refresh so new publications can be added to the assay-scope table.

Genes outside that panel can still carry functional evidence through the supplement at `data/clinmave_supplement/`, built from source files the ClinMAVE team sends directly. It currently holds TERT and IDH1.

Curated data snapshots are refreshed with these utilities. Each writes its data only when the content changed, together with a machine-readable manifest (source URL, snapshot date, source version where one exists, checksum):

| Data | Utility | Manifest |
| --- | --- | --- |
| OncoKB Cancer Gene List, `data/OncoKB_CancerGeneList.tsv` | `python -m app.services.utilities.oncokb_gene_list` | `data/OncoKB_CancerGeneList.tsv.manifest.json` |
| ClinMAVE panel, `data/clinmave/` | `python -m app.services.utilities.clinmave_downloader` | `data/clinmave/download-manifest.csv`, `data/clinmave/SOURCE.md` |
| CIViC oncogenicity assertions, `data/civic/oncogenicity_assertions.tsv` | `python -m app.services.utilities.civic_assertions_downloader` | `data/civic/oncogenicity_assertions.tsv.manifest.json` |
| cBioPortal hotspot supplement, `data/hotspots_supplement.csv` | `python -m app.services.utilities.hotspot_supplement_builder` | `data/hotspots_supplement.csv.manifest.json` |
| ClinGen OM1 domain table, `data/om1_clingen_domains_seed.csv` (run on demand and reviewed) | `python -m app.services.utilities.clingen_om1_seed_builder` | `data/om1_clingen_domains_seed.csv.manifest.json` |
| ClinMAVE supplement, `data/clinmave_supplement/` (run on demand, when a new source file arrives) | `python -m app.services.utilities.clinmave_supplement_builder` | `data/clinmave_supplement/build-manifest.csv`, `data/clinmave_supplement/SOURCE.md` |

`python -m app.services.utilities.refresh_data` runs the first four in one go (OncoKB first, since the others use its gene roles) and prints a summary of what changed (including each source's size before and after), with a draft changelog entry. Before writing, each downloader runs a sanity gate: the expected columns must be present, and the data must not be empty or more than 20% smaller than the previous snapshot (for ClinMAVE, per gene and for the panel as a whole, checked before any file is removed). If the gate fails, the previous data is kept and the source is reported as failed, so an unannounced upstream format change shows up as a failure rather than as a quiet loss of evidence. The OM1 builder is not included; it is run on demand and its output reviewed. A monthly GitHub Actions workflow (`.github/workflows/data-refresh.yml`, also runnable by hand from the Actions tab) runs the refresh command and opens a pull request when any data changed; when nothing changed, it does nothing. The workflow never approves or merges; pull requests wait for review. It needs the repository setting "Allow GitHub Actions to create and approve pull requests" (Settings → Actions → General; GitHub has no create-only option) and only runs on a schedule from the default branch. A failing source fails the job, which GitHub reports by email.

The current computational pipeline is intentionally narrow:

- `OP1` is applied when `CADD PHRED >= 15` or the SpliceAI max delta score is `>= 0.20` (predicted splicing effect), including non-missense variants; `matchedData.op1Lines` records which line fired
- `SBP1` is applied only for missense variants when `CADD PHRED < 15` and `FATHMM-XF` is concordantly benign or neutral
- `FATHMM-XF` values currently come from Ensembl REST VEP `dbNSFP` fields such as `fathmm-xf_coding_pred`; SpliceAI scores come from VEP's `SpliceAI=1` option (precomputed for SNVs, 1-base insertions, and deletions up to 4 bases)
- `SBP2` (predictive lane) requires a synonymous variant with `phyloP < 2.0` and a SpliceAI max delta score `<= 0.10` (no predicted splicing impact); without SpliceAI scores it falls back to the conservation-only check and records that splicing was not assessed

The bundled hotspot workbook at `data/hotspots_v2.xlsx` is sourced from Cancer Hotspots: https://www.cancerhotspots.org/#/home

The current hotspot pipeline loads that workbook into an in-memory cache on first use. It applies the legacy `OS3`, `OM3`, and `OP3` thresholds using exact gene plus protein-event matching, with SNVs requiring exact amino-acid substitution agreement and indels limited to direct matches supported by the workbook's native representation. For SNVs, residue and same-change counts are each the higher of the workbook and the cBioPortal supplement (`data/hotspots_supplement.csv`), which adds hematologic cohorts and only supplies `OM3`/`OS3`. Recurrent TERT promoter variants are matched on genomic position from `data/noncoding_hotspots.csv`.

The current OM1 pipeline uses the curated local ClinGen-derived table at `data/om1_clingen_domains_seed.csv`. Runtime evaluation is intentionally limited to rows with `rowStatus=ready`, requires a MANE Select transcript consequence with a localized protein-altering event and resolvable residue position or span, and applies `OM1` with score `2` when that event overlaps a curated critical domain interval.

Coordinate conventions currently used by the normalizer include:

- `chrom` values like `chr13`, `chrX`, `chrY`, and `chrM`
- `chrom_num` values like `13`, `23` for X, `24` for Y, and `M` for mitochondrial variants

## Disclaimer

This repository is a rapid prototyping implementation designed to support experimentation.
It is a wholly automated algorithm based on curated knowledge sets that are evolving and generally capture only a subset of the knowledge present in the medical literature.
As a result, the algorithm can undercall oncogenicity scores, especially relative to pipelines that include manual curation.
It is not fit for actual clinical use and must not be used for patient care or clinical decision-making.