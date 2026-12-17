# Changelog

All notable changes to the oncogenicity predictor, newest first. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

Versions follow semantic versioning keyed to scoring behaviour:

- **major**: any change that can alter a score, evidence code, or classification
- **minor**: output or API additions that change no score, and curated-data refreshes
- **patch**: fixes with no intended scoring change, and documentation

The running version is reported by `GET /health` and in each FHIR Observation's `method.coding[0].version`.

## [3.1.0] - 2026-12-16

No score, evidence code, or classification changes for the genes reported before.

### Added

- **Genes an inversion flips whole are reported.** `/predictSVOncogenicity` looked for an inversion's genes only within 5 kb of each breakpoint, so a gene inside the inverted segment got no Observation and a client could only say it wasn't assessed. The whole segment is now searched, and a gene it contains, with 5 kb on each side at every end of the breakpoint intervals, is VUS because the rules don't apply. For a tumor suppressor, loss of function is not met: "The inversion contains all of PTEN without breaking it, so the gene is intact." Such genes need no transcript coordinates or VEP. Like a large deletion or duplication, a large inversion can now return many genes.
- **Both rules are reported for every gene.** Each Observation now has a component for loss of function in a tumor suppressor and one for amplification of an oncogene, even when a rule doesn't apply to the gene or the change. A rule that doesn't apply is not met (`valueBoolean` false), and its text says why: "NTRK1 isn't a tumor suppressor in OncoKB.", "OR4F5 isn't an oncogene in OncoKB.", "An inversion isn't a copy number gain.", "Copy number 1 is a loss, not a gain." When the rules don't apply, the classification text gives those reasons, for example "VUS: rules don't apply. NTRK1 isn't a tumor suppressor in OncoKB. An inversion isn't a copy number gain." (was "No rule covers this change in NTRK1."). A gene that isn't a cancer gene keeps its classification text.

### Fixed

- **`/predictSVOncogenicity` says why loss of function in a tumor suppressor isn't met.** "No loss of function of <transcript> found." gave no reason. The statement now gives the coordinate reason, then what VEP found, for example "The deletion lies 1,168 bases outside the coding sequence of NM_000546.6. VEP finds no loss of function." The distance is the smallest over the breakpoint intervals. The other reasons: an in-frame insertion or tandem duplication; a frameshift without NMD predicted (in the last exon, or near the end of the second-to-last exon); both inversion breakpoints in the same intron; a duplication extending beyond the transcript, which leaves a complete copy. A copy number change is named as a copy number loss or gain.

## [3.0.0] - 2026-12-16

### Changed

- **Unreliable coding coordinates are no longer used by `/predictSVOncogenicity`.** Some transcripts on the genomics server have a wrong coding start (BCL9 NM_004326.4 on GRCh37 had 4,427,249, outside the gene, instead of 147,083,635), which could make a rule answer wrongly: a gain covering all of BCL9 was said not to cover its coding sequence. A transcript is now used only when its coding start and end each fall inside one of its exons; otherwise the rules that need it give not enough information, and the gene is VUS. About 90 cancer genes per build were affected at the time, including PTEN, NF1, SMARCB1 and SDHB on GRCh38. Major version because a classification can change (from possibly oncogenic to VUS, or a wrong "not met" to not enough information).
- The statement for a gene without usable coordinates is now "No reliable transcript coordinates for <gene>." (was "No transcript coordinates for <gene>.").

## [2.1.2] - 2026-12-16

No score, evidence code, or classification changes.

### Fixed

- **Faster `/predictSVOncogenicity` for large SVs.** VEP is no longer called for a tumor suppressor that a deletion or duplication covers whole (with its 5 kb flanks, at every end of the breakpoint intervals), since the coordinate check settles it. Transcript coordinates are fetched only when a rule tested uses them, and genomics server lookups (gene windows, transcript coordinates) run in parallel. Classifications are unchanged: checked against 2.1.1 on 52 real SVs reaching up to 708 genes each (635 s in all before, 198 s after; a 708-gene duplication went from 296 s to 27 s). One reason can change: a tumor suppressor that a duplication contains whole, and whose transcript coordinates can't be fetched, is now VUS because the rules don't apply rather than for not enough information, since it no longer needs them.
- A duplication containing a whole tumor suppressor now says so: "The duplication contains all of <gene>; duplicating a whole gene isn't a loss of function." (was "No loss of function of <transcript> found.").

## [2.1.1] - 2026-12-16

No score, evidence code, or classification changes.

### Fixed

- **Clearer amplification statements** from `/predictSVOncogenicity`, which clinicians read: the catalog is named in full instead of "CGI", and a missing listing says where the driver isn't listed rather than implying it isn't a driver. For example, "CGI doesn't list amplification of PRKDC in Non-Small Cell Lung Cancer." is now "Amplification of PRKDC isn't listed as a driver of Non-Small Cell Lung Cancer in the Cancer Genome Interpreter catalog." Likewise for a met rule, and for a tumor type the catalog doesn't cover.

## [2.1.0] - 2026-12-16

No existing score, evidence code, or classification changes.

### API / output changes

- **New endpoint, `GET` and `POST /predictSVOncogenicity`:** classifies a structural variant's effect on each gene it touches as Possibly oncogenic or VUS, with the reason. Input is a genome build (`GRCh37` or `GRCh38`), an optional tumor type, and VCF rows pasted unchanged (the 8 fixed columns only, with `INFO/SVTYPE` required). Returns a FHIR Bundle with one Observation per SV and gene, carrying the gene (`gene-studied`) and build (`reference-sequence-assembly`) as in the Genomics Reporting IG, one component per rule tested, and the submitted row. The rules are this project's own, built from published pieces, and not validated; see `docs/evidence-and-scoring.md`.
- **`GET /predictOncogenicity` now returns a FHIR Bundle** holding its one Observation, instead of the bare Observation. The Observation itself is unchanged. Callers of this GET must read `entry[0].resource`.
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
