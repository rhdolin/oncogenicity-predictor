# Changelog

All notable changes to the oncogenicity predictor, newest first. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

Versions follow semantic versioning keyed to scoring behaviour:

- **major**: any change that can alter a score, evidence code, or classification, or a change that breaks existing API clients
- **minor**: output or API additions that change no score, and curated-data refreshes
- **patch**: fixes with no intended scoring change, and documentation

A version is released when a piece of work is complete and tested; its number is chosen then, from what changed since the last release. To release, set `ALGORITHM_VERSION` in `app/version.py` to the new number, rename [Unreleased] to the version and date, commit, tag, and publish a GitHub release. Between releases, changes are listed under [Unreleased] and the code keeps reporting the last release.

The running version is reported by `GET /health` and in each FHIR Observation's `method.coding[0].version`.

## [Unreleased]

### Changed

- **VEP requests wait longer and are retried less:** a 60-second timeout (was 30) and one retry (was 3) by default (`VEP_MAX_RETRIES`). An uncached VEP request with the plugins takes 12–23 s and longer when Ensembl is busy, so 30 seconds cut requests off and the retries multiplied the wait: a prediction could take several minutes before failing. Applies to simple variants and to the SV endpoint's VEP calls. No score changes.

### Fixed

- **`/predictSVOncogenicity` no longer fails when the genomics server doesn't have one gene's transcript.** In 3.0.0, the server's refusal (HTTP 400) for one transcript failed the whole request with HTTP 502, for example any SV reaching VEGFA on GRCh37 (NM_001171623). That gene is again VUS for not enough information ("No reliable transcript coordinates for VEGFA."), and the other genes are classified. Only a server that can't be reached after retries fails the request.

## [3.0.0] - 2026-12-17

No existing simple-variant score, evidence code, or classification changes.

### API / output changes

- **New endpoint, `GET` and `POST /predictSVOncogenicity`:** classifies a structural variant's effect on each gene it touches as Possibly oncogenic or VUS, with the reason. Input is a genome build (`GRCh37` or `GRCh38`), an optional tumor type, and VCF rows pasted unchanged (the 8 fixed columns only, with `INFO/SVTYPE` required). Returns a FHIR Bundle with one Observation per SV and gene, carrying the gene (`gene-studied`) and build (`reference-sequence-assembly`) as in the Genomics Reporting IG, the submitted row, and one component for each of the two rules, loss of function in a tumor suppressor and amplification of an oncogene, met or not, with why in words clinicians read. The rules are this project's own, built from published pieces, and not validated; see `docs/evidence-and-scoring.md`. In particular:
  - Genes are those the SV reaches, with 5 kb on each side; for an inversion, every gene in the inverted segment, a gene it flips whole being intact.
  - A deletion or copy number loss containing a whole tumor suppressor is loss of function, and a duplication containing one isn't, without needing transcript coordinates or VEP.
  - A met amplification rule says, for example, "The gain includes all of MET's coding sequence (NM_000245.4), at copy number 5, and amplification of MET is listed as a driver of Non-Small Cell Lung Cancer in the Cancer Genome Interpreter catalog."
  - A rule that doesn't apply to the gene or the change is not met, with the reason (for example "NTRK1 isn't a tumor suppressor in OncoKB.", "An inversion isn't a copy number gain."). When loss of function isn't met, the statement gives the coordinate reason and what VEP found (for example "The deletion lies 1,168 bases outside the coding sequence of NM_000546.6. VEP finds no loss of function.").
  - Transcript coordinates whose coding start or end falls outside the transcript's exons aren't used (some on the genomics server have been wrong); the rules that need them give not enough information.
  - If the genomics server can't give the genes, or the transcript coordinates a rule needs, after retries, the request returns HTTP 502 rather than a prediction.
  - Genomics server lookups run in parallel, at most 4 at a time, and are retried up to 3 times (after 2, 5 and 10 seconds); VEP and transcript coordinates are fetched only when a rule needs them.
- **Breaking: `GET /predictOncogenicity` now returns a FHIR Bundle** holding its one Observation, instead of the bare Observation. The Observation itself is unchanged. Callers of this GET must read `entry[0].resource`.
- New tumor types `Colorectal Cancer` and `Hepatocellular Carcinoma`. The simple-variant rules have no mapping for them, so their scores don't change.
- FHIR Observation components can now carry `valueCodeableConcept` and `valueBoolean` (used by the SV endpoint). A component with no interpretation now omits `interpretation`, and a CodeableConcept with no coding omits `coding`, instead of emitting empty lists.

### Data

- CGI catalog of cancer genes (`data/cgi_cancer_genes_upon_mutations_or_CNAs.tsv`, `data/cgi_cancer_acronyms.tsv`; CC BY-NC 4.0) and the CGI codes for each tumor type (`data/cgi_tumor_types.csv`), used by the SV amplification rule.

## [2.0.0] - 2026-12-04

### Scoring changes

- **SpliceAI:** OP1 now also applies when the SpliceAI maximum delta score is ≥ 0.20 (predicted splicing effect), in addition to CADD ≥ 15. SBP2 now also requires a SpliceAI maximum delta score ≤ 0.10 (no predicted splicing impact); without SpliceAI scores it uses the conservation check alone.
- **Gene roles** now come from the OncoKB Cancer Gene List (oncogene, tumor suppressor, or both), replacing the previous gene dictionary. This affects OVS1, OM2, and the functional lane.
- **OVS1** now applies to null variants in genes with both oncogene and tumor suppressor roles without requiring `tumorType`, unless the supplied tumor type maps the gene to oncogene.
- **OS1/OM4:** CIViC oncogenicity assertions (Accepted or Submitted; Oncogenic or Likely Oncogenic) now establish a variant as oncogenic, alongside ClinVar.
- **OS1/OM4 ClinVar matching** now compares the protein change in the ClinVar record's title (preferred transcript) instead of every isoform alias. OM4 now requires the established change to be missense.
- **Hotspots:** residue and same-change counts are now the higher of Cancer Hotspots and a cBioPortal supplement that adds hematologic cohorts. The supplement can supply OM3/OS3 but never OP3. Recurrent TERT promoter variants (e.g. C228T, C250T) are now matched by genomic position.
- **Functional lane:** missense variants with no exact ClinMAVE match now match the same amino-acid change on the same transcript. The ClinMAVE panel is expanded from 26 to 202 genes (every ClinMAVE gene with an OncoKB role).
- **OM1:** the ClinGen domain table now covers all OncoKB oncogene/tumor suppressor genes, including verified residue ranges extracted from ClinGen rule text for 9 more genes (18 genes in total).
- **CADD fix:** CADD scores now come from Ensembl VEP's CADD plugin. Previously they came from dbNSFP's copy, which is wrong for many variants. This can change OP1 and SBP1.

### API / output changes

- FHIR Observation: new `tumor-type` extension when `tumorType` is supplied (copied onto every Observation in a batch).
- FHIR Observation: `method` now has a `coding` whose `version` carries the predictor version (e.g. `2.0.0`); `method.text` also shows the full version.
- `/summarizeEvidence`: new `algorithmVersion`, `tumorType`, and `annotationError` (cause of a VEP annotation failure, per query form) fields.
- `matchedData` records the curated-data snapshot each lane used (`dataSnapshots`), plus the new provenance fields (e.g. `op1Lines`, `matchType`, `countSources`, `establishedBy`, `civicAssertions`, `caddSource`).
- `GET /` and `GET /health` report the algorithm version; `/health` also reports each curated data source's snapshot date.

### Reliability

- VEP calls are retried on timeouts, network errors, 429, and 5xx, honoring `Retry-After`. In the v1 evaluation, 20 ClinVar variants failed annotation; all now evaluate.

### Data

- OncoKB Cancer Gene List, data version v7.8 (downloaded 2026-12-04).
- ClinMAVE snapshot 2026-12-03/04, 202 genes, stored compressed.
- CIViC oncogenicity assertions snapshot 2026-12-04.
- cBioPortal hotspot supplement snapshot 2026-12-03 (MSK-IMPACT 50K, plus the largest public AML, MDS, CLL, and DLBCL cohorts).
- TERT promoter hotspot table (MSK-IMPACT 2017).
- ClinGen OM1 domain table rebuilt 2026-12-04.
- Monthly automated data refresh that opens a pull request for review when data changes, with sanity checks that keep the previous data if a download looks wrong.

### Evaluation

Compared with v1 (details in `evaluation/output/v2/evaluation-review-v2.md`): oncogenic variants undercalled fell from 78 to 47 across the three reference sets. Category agreement: Horak 71.3% → 78.7%, OncoV1Manual 71.9% → 80.7%, ClinVar 88.2% → 88.0%.

## [1.0.0] - 2026-10-05

- Initial versioned release: the algorithm evaluated on 2026-09-22 (tagged retrospectively on 2026-12-04).
