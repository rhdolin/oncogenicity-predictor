# Evidence And Scoring Specification

## Purpose

This document is the working specification for the oncogenicity evidence pipelines, the current overall score aggregation layer, the current prediction rendering, and the structural-variant rules.

It describes the current code (`ALGORITHM_VERSION` in `app/version.py`; changes listed in [CHANGELOG.md](../CHANGELOG.md), with those not yet released under Unreleased). Earlier rules are in this file at their tags: version 1 at `v1.0.0`, version 2 at `v2.0.0`.

- The architecture document describes where evidence and scoring fit in the system.
- This document defines the rule logic, data dependencies, and response semantics for each evidence pipeline.
- The final client-facing prediction payload does not include `AnnotatedVariant` or `NormalizedVariant` objects.

## Current State Summary

The repository currently implements these evidence pipelines:

- population
- computational
- hotspots
- predictive
- om1
- op2
- functional

Current overall scoring applies a small deterministic interaction-resolution step, sums only score-contributing evidence, maps the adjusted total into a final classification, and returns one FHIR Observation-style result per queried variant.

## Scope

- shared evidence result shape and semantics
- rule order and availability behavior for each implemented pipeline
- current data sources and matching strategies
- current implemented pipelines
- current overall score aggregation and prediction rendering

## Shared Evidence Result Shape

Each pipeline emits one `EvidenceResult`.

Current model shape:

```json
{
  "score": 1,
  "evidenceCode": "OP4",
  "evidenceStatement": "Present at low frequency in gnomAD (<=1%; observed 0.20%).",
  "status": "applied",
  "suppressionReason": null,
  "source": "vep",
  "matchedData": {
    "maxSubpopulationAf": 0.002,
    "maxSubpopulationLabel": "gnomade_nfe",
    "maxOverallAf": 0.0015,
    "maxOverallLabel": "gnomadg"
  },
  "dataAbsentReason": null
}
```

Current field meanings:

- `score`: signed integer contribution from the pipeline
- `evidenceCode`: the applied evidence code when one exists, otherwise `null`
- `evidenceStatement`: human-readable explanation of the outcome
- `status`: currently constrained to `applied`, `suppressed`, or `not_available`
- `suppressionReason`: top-level explanation when a matched criterion is excluded from final scoring
- `source`: immediate source or pipeline label used by the rule
- `matchedData`: structured audit trail for the decision when available. Lanes that consult curated local data (hotspots, predictive, OM1, OP2, functional) include `matchedData.dataSnapshots`, giving the snapshot date (and source version, where known) of each source used, e.g. `{"clinmave": {"source": "ClinMAVE", "snapshotDate": "2026-12-04"}}`
- `dataAbsentReason`: reason token used when the pipeline is not available

Current status semantics are intentionally narrow:

- `applied` means the pipeline had enough information to evaluate its current rule set and its score contributes to the final sum, including score `0` outcomes where no rule fired or where matching data supported a neutral outcome
- `suppressed` means the pipeline matched a criterion with its original score and code preserved, but that criterion is excluded from final scoring by a deterministic interaction rule
- `not_available` means the pipeline could not be defensibly evaluated because required annotation, context, or local source data was missing, unreadable, or unsupported

Each evidence pipeline emits at most one result. When a pipeline contains multiple criteria, they are evaluated in a defined priority order and the first matching criterion wins. If no criterion matches but the pipeline had enough information to evaluate its current rule set, the pipeline returns a single `applied` result with score `0`.

At the overall summary level, the service can also report prediction unavailability. When no evidence lanes are evaluable, the summary returns:

- `overallScore = null`
- `overallClassification = null`
- top-level `dataAbsentReason`
- top-level `predictionStatement`

## Population Pipeline

### Purpose

The population pipeline interprets gnomAD allele-frequency data and emits one evidence result for population-based oncogenicity support or benign support.

### Current Upstream Inputs

The current predictor implementation collapses VEP population output into:

- `basicAnnotation.population.maxSubpopulationAf`
- `basicAnnotation.population.maxSubpopulationLabel`
- `basicAnnotation.population.maxOverallAf`
- `basicAnnotation.population.maxOverallLabel`

These values are derived from Ensembl REST VEP `colocated_variants[].frequencies` fields.

More specifically, the repository does not query a standalone gnomAD release directly. It calls the current-assembly Ensembl REST VEP endpoint and uses the gnomAD frequency fields that VEP returns. That means:

- gnomAD exomes overall and subpopulation fields: `gnomade` and `gnomade_*`
- gnomAD genomes overall and subpopulation fields: `gnomadg` and `gnomadg_*`

The exact underlying gnomAD release is therefore controlled by the Ensembl VEP service release rather than by a separate repository-level configuration.

### Current Decision Basis

The current logic:

1. Prefers the ALT allele bucket from VEP `allele_string` and `frequencies`.
2. Computes the maximum observed subpopulation allele frequency across `gnomade_*` and `gnomadg_*` population fields.
3. Separately computes the maximum observed overall allele frequency across `gnomade` and `gnomadg`.
4. Uses the maximum subpopulation allele frequency if available.
5. Falls back to the maximum overall allele frequency if no subpopulation value is available.
6. Falls back to `0.0` if VEP annotation succeeds but no usable population frequency is available.

The scoring rule is driven by one effective allele frequency chosen in this order:

1. `maxSubpopulationAf`
2. `maxOverallAf`
3. `0.0`

### Current Rule Mapping

- effective AF `> 0.05` -> `SBVS1`, score `-8`
- else effective AF `> 0.01` -> `SBS1`, score `-4`
- else -> `OP4`, score `1`

This means the current policy treats both of these as `OP4`:

- complete absence from controls
- low frequency less than or equal to `1%`

### Current Availability Semantics

- `not_available` when annotation failed and population data is unavailable
- `applied` when annotation succeeded, even if no population frequency fields were present, because that case is interpreted as effective AF `0.0`

## Computational Pipeline

### Purpose

The computational pipeline applies a narrow rule set using Ensembl VEP-exposed `CADD`, `SpliceAI`, and `FATHMM-XF` annotations.

### Current Upstream Inputs

The current annotation step populates:

- `computationalAnnotation.cadd.phred`
- `computationalAnnotation.cadd.raw`
- `computationalAnnotation.fathmmXfCoding.prediction`
- `computationalAnnotation.fathmmXfCoding.score`
- `computationalAnnotation.fathmmXfCoding.rankscore`
- `computationalAnnotation.spliceAi.maxDeltaScore` (maximum of the SpliceAI acceptor/donor gain/loss delta scores)
- `basicAnnotation.mostSevereConsequence`

These values currently come from Ensembl REST VEP with:

- `CADD=1` (the CADD plugin, scoring from the genome-wide CADD files; `CADD=true` does not enable it)
- `dbNSFP=ALL`
- `SpliceAI=1` (precomputed scores: SNVs, 1-base insertions, deletions up to 4 bases; larger indels have none)

The implementation extracts the needed `FATHMM-XF` fields from the returned `dbNSFP` payload because explicit field requests proved unreliable for this repository.

CADD is taken only from the CADD plugin's output, recognized by a numeric raw score. dbNSFP writes fields with the same names (`cadd_phred`, `cadd_raw`, with `.` for a missing raw score) whose values are wrong for many variants, so they are never used. If the main response carries no plugin CADD, a separate CADD-only VEP request is made; if that has none either, CADD is unavailable. `computationalAnnotation.cadd.source` and `matchedData.caddSource` record `cadd_plugin` or `cadd_plugin_dedicated_request`.

### Current Rule Order

1. `OP1`
2. `SBP1`
3. else score `0` with `applied`

### Current Rule Mapping

- `OP1` when `CADD PHRED >= 15` or SpliceAI max delta score `>= 0.20` (ClinGen SVI threshold supporting a splicing effect, Walker et al. 2023), including non-missense variants. It is a single `OP1` (+1) whichever lines fire; `matchedData.op1Lines` lists them (`CADD`, `SpliceAI`). Without SpliceAI scores, `OP1` uses CADD alone. Because `OP1` is evaluated first, a predicted splicing effect also prevents `SBP1`
- `SBP1` when all of the following are true:
- `mostSevereConsequence == "missense_variant"`
- `CADD PHRED < 15`
- `FATHMM-XF` prediction is benign or neutral

Low `CADD` alone does not trigger `SBP1`. Non-missense variants are not eligible for the current benign computational rule.

### Current Availability Semantics

- `not_available` when annotation failed
- `not_available` when `CADD` is unavailable, unless the SpliceAI line applies `OP1`
- `applied` score `0` when computational data was sufficient to evaluate the implemented rule set but no code fired

## Hotspots Pipeline

### Purpose

The hotspots pipeline evaluates the bundled Cancer Hotspots workbook, a cBioPortal hotspot supplement, and a small non-coding hotspot table against the variant.

### Current Data Source

- local workbook: `data/hotspots_v2.xlsx`
- source provenance: [Cancer Hotspots](https://www.cancerhotspots.org/#/home)
- supplement: `data/hotspots_supplement.csv`, unique-patient counts per residue and per single-residue protein change from public cBioPortal cohorts, including hematologic cancers (built by `app/services/utilities/hotspot_supplement_builder.py`; cohorts and rules in its manifest). Only changes seen in at least 10 patients are kept
- non-coding table: `data/noncoding_hotspots.csv`, recurrent TERT promoter variants with tumor-sample counts from MSK-IMPACT 2017

### Current Data Access Strategy

- the workbook is parsed into an in-memory index on first use
- the service does not reopen the workbook for every variant
- unreadable or missing workbook data is treated as pipeline unavailability rather than as a score `0` evaluation

### Current Match Policy

- matching is gene-centric because the workbook is not transcript-indexed
- transcript consequences are evaluated in order, and the first defensible hotspot match wins
- SNVs require exact match on gene, amino-acid position, reference amino acid, and alternate amino acid
- indels are supported only when the transcript consequence can be compared directly to the workbook's native event representation
- there is no separate indel normalization layer beyond the current direct event matching
- SNVs: the residue count (`mutationCount`) and the same-change count (`variantCount`) are each the higher of Cancer Hotspots and the supplement, not the sum (ties go to Cancer Hotspots); `matchedData.countSources` records which source supplied each count, alongside both sources' raw counts. The supplement contributes only when it contains the exact protein change; a supplement residue count alone creates no evidence. Indels use Cancer Hotspots only
- non-coding variants: matched on the normalized GRCh38 genomic HGVS (e.g. `NC_000005.10:g.1295113G>A`, TERT C228T) before the gene-symbol requirement, since promoter variants normalize without a gene symbol

### Current Rule Mapping

- `OS3` when hotspot `mutation_count >= 50` and exact protein-event `variant_count >= 10`, score `4`
- `OM3` when exact protein-event `variant_count >= 10` but `OS3` does not apply, score `2`
- `OP3` when exact protein-event `variant_count` is between `1` and `9`, score `1`. `OP3` comes only from Cancer Hotspots, whose residues are statistically defined hotspots; the supplement and the non-coding table never supply `OP3`
- else score `0`

### Current Availability Semantics

- `not_available` when annotation failed
- `not_available` when the normalized gene symbol is unavailable and the variant is not in the non-coding table
- `not_available` when the local hotspot workbook is missing or unreadable
- `applied` score `0` when no transcript consequence yields a defensible hotspot match

## Predictive Pipeline

### Purpose

The predictive pipeline combines deterministic consequence-based logic with ClinVar-backed protein-change matching.

### Current Upstream Inputs

The current implementation depends on:

- `normalizedVariant.geneSymbol`
- `normalizedVariant.protein.short_name`
- `normalizedVariant.protein.hgvs_3letter`
- `basicAnnotation.mostSevereConsequence`
- `computationalAnnotation.phyloP100wayVertebrate`
- `computationalAnnotation.spliceAi.maxDeltaScore`
- optional `tumorType`
- local gene roles from the OncoKB Cancer Gene List, `data/OncoKB_CancerGeneList.tsv` (`Gene Type`: `ONCOGENE`, `TSG`, `ONCOGENE_AND_TSG`; other values or absent genes have no role)
- ClinVar E-utilities search and summary lookups
- local CIViC oncogenicity assertion snapshot, `data/civic/oncogenicity_assertions.tsv` (Accepted and Submitted assertions)

### Current Role Resolution Policy

Genes resolve from the OncoKB Cancer Gene List as oncogene, tumor suppressor gene, both (`ONCOGENE_AND_TSG`), or neither.

For dual-role genes, optional `tumorType` can resolve whether the queried context behaves as oncogene or tumor suppressor gene; `GATA3` is currently the only gene with a tumor-type mapping.

- `OVS1` (dual-role policy): a null variant in a dual-role gene is treated as acting through its tumor suppressor role, since loss of function is the tumor suppressor mechanism, so `OVS1` applies without a tumor type (`matchedData.ovs1RoleBasis = "dual_role_policy"`). If the supplied tumor type explicitly maps the gene to oncogene (e.g. `GATA3` in `Hodgkin Lymphoma`), `OVS1` is not applied.
- `OM2` and other direction-dependent rules: if a dual-role gene cannot be resolved for the supplied tumor type, those rules are treated as unavailable rather than evaluated as neutral.

### Current Rule Order

1. `OVS1`
2. `OS1`
3. `OM2`
4. `SBP2`
5. `OM4`
6. else score `0` with `applied`

### Current Rule Mapping

- `OVS1`, score `8`: null variant in a resolved tumor suppressor gene context, or in a dual-role gene unless the tumor type maps it to oncogene
- `OS1`, score `4`: same amino acid change as a variant established as oncogenic by ClinVar (somatic oncogenicity classification) or by a CIViC oncogenicity assertion
- `OM2`, score `2`: in-frame insertion or deletion in a resolved oncogene or tumor suppressor gene context, or `stop_lost` in a resolved tumor suppressor gene context
- `SBP2`, score `-1`: synonymous variant with `phyloP100wayVertebrate < 2.0` (conservation score) and SpliceAI max delta score `<= 0.10` (ClinGen SVI threshold for no splicing impact). Horak's SBP2 requires that splicing predictors show no impact. If SpliceAI is unavailable, `SBP2` uses the conservation check alone; `matchedData.sbp2SplicingCheck` records `no_predicted_impact`, `predicted_impact` (SBP2 not applied), or `spliceai_unavailable`
- `OM4`, score `2`: missense variant at an amino-acid residue where a different missense variant is established as oncogenic in ClinVar or by a CIViC oncogenicity assertion

### Current ClinVar Match Policy

- ClinVar ESearch uses fielded queries built from gene plus protein tokens
- Entrez `[varnam]` search is not treated as exact matching
- returned ClinVar summaries are compared on the protein change in the record's title (its preferred transcript, normally MANE Select, e.g. `(p.Gly464Val)`), not on the `protein_change` alias list, which mixes residue numbers from every isoform
- `OS1` requires the same one-letter protein change; `OM4` requires the ClinVar change to be a different missense change (not nonsense or synonymous) at the same residue
- ClinVar lookup failure is treated as `not_available` for the affected rule path rather than as a neutral score `0`, unless CIViC establishes the variant

### Current CIViC Match Policy

- assertions count when their significance is Oncogenic or Likely Oncogenic and their status is Accepted or Submitted; the assertion's disease does not matter (OS1/OM4 are not tumor-type dependent) but is recorded
- only single-variant `GeneVariant` assertions are indexed; fusions and multi-variant molecular profiles are skipped
- `OS1`: the CIViC variant has the same ClinGen Allele Registry ID as the queried variant, or the same gene and one-letter protein change (e.g. `D835Y`)
- `OM4`: a CIViC missense variant at the same gene and residue with a different alternate amino acid
- ClinVar and CIViC are both checked; `matchedData.establishedBy` lists `ClinVar`, `CIViC`, or both, and `matchedData.civicAssertions` gives each matched assertion's ID, status, significance, disease, variant, CAID, and how it matched
- the snapshot is loaded once into memory; no CIViC calls are made at prediction time

### Current Availability Semantics

- `not_available` when annotation failed
- `not_available` when required local fields for a rule path are unavailable, such as missing gene symbol, missing residue token, or missing `phyloP`
- `not_available` when a direction-dependent rule (e.g. `OM2`) needs a dual-role gene resolved but tumor type is missing or unresolved for the current mapping
- `not_available` when the relevant ClinVar lookup fails
- `applied` score `0` when the pipeline had enough information to evaluate the current predictive rule set but no rule fired

## Functional Pipeline

### Purpose

The functional pipeline uses locally retained [ClinMAVE](https://ngdc.cncb.ac.cn/clinmave/) per-gene CSV exports, plus a supplement of genes ClinMAVE does not yet cover, to map curated functional assay results into `OS2`, `SBS2`, or a neutral score of `0`. Results whose assay readout does not bear on oncogenicity are excluded before scoring.

### Current Upstream Inputs

The current implementation depends on:

- `normalizedVariant.geneSymbol`
- `normalizedVariant.transcript_hgvs.mane_select_b38`
- optional `tumorType`
- local ClinMAVE files under `data/clinmave/variants.<GENE>.csv.gz` (gzip-compressed ClinMAVE exports; panel rule and provenance in `data/clinmave/SOURCE.md`)
- local supplement files under `data/clinmave_supplement/variants.<GENE>.csv.gz`, in the same schema: functional data for genes the public ClinMAVE release does not cover, provided directly by the ClinMAVE team and rewritten by `app/services/utilities/clinmave_supplement_builder.py` (provenance in `data/clinmave_supplement/SOURCE.md`). A separate directory because the downloader deletes anything in `data/clinmave/` whose gene is not in the ClinMAVE panel
- the assay-scope table `data/clinmave_assay_scope.csv`, which records per publication what each study's results may be used for
- local gene roles from the OncoKB Cancer Gene List, `data/OncoKB_CancerGeneList.tsv` (`Gene Type`: `ONCOGENE`, `TSG`, `ONCOGENE_AND_TSG`; other values or absent genes have no role)

ClinMAVE `Identifier` values are normalized from forms like:

- `NM_000051.4(ATM):c.283C>T (p.Gln95Ter)`

to transcript HGVS strings like:

- `NM_000051.4:c.283C>T`

The pipeline first performs exact equality matching against `mane_select_b38`, then, for missense variants only, a protein-level fallback.

### Current Match Policy

- primary match key: `normalizedVariant.transcript_hgvs.mane_select_b38`, by exact string equality after ClinMAVE identifier normalization
- protein-level fallback, only if the exact match finds nothing and the most severe consequence is `missense_variant`: match ClinMAVE rows with the same three-letter missense change (parsed from the `(p.…)` part of the ClinMAVE `Identifier`, e.g. `p.Arg175His`) on the same transcript accession, ignoring version. A different nucleotide change producing the same amino-acid change therefore matches. Synonymous, truncating, and indel variants use exact matching only
- `matchedData.matchType` records `exact` or `protein`; `matchingClinmaveIdentifiers` lists the matched rows, `maneSelectB38` is the queried variant and `clinmaveTranscriptHgvs` the matched ClinMAVE row's transcript HGVS
- genomic fallback, tried whenever the transcript key cannot reach a row: the variant's GRCh38 coordinate (chromosome, position, reference, alternate) is looked up against a coordinate index built over the supplement cache. This is what makes a non-coding variant reachable at all - a TERT promoter variant resolves to no gene symbol and no MANE coding HGVS, so without it the lane stops before matching. The index covers the supplement only; the main cache is coding and the transcript key already reaches it. `matchedData.matchType` records `genomic`
- no fallback to alternate transcripts
- if the queried gene is not present in the retained ClinMAVE panel, return `not_available`
- if the gene is present but the variant is not found, return `not_available`

### Current Assay-Scope Policy

A ClinMAVE row says a variant was gain-of-function, loss-of-function or functionally normal *in the assay that study ran*; it does not say the readout bears on oncogenicity. `data/clinmave_assay_scope.csv` records, per publication and optionally per gene and per phenotype, whether each of the three classifications may count. Matched rows are filtered through it before the conflict check and before any rule fires.

- resolution is most-specific-wins, scored `(2 if gene given) + (1 if phenotype given)`, so a gene override beats a phenotype override and both beat the publication default
- a publication with no row in the table admits every result in both directions, which is the pre-existing behaviour; `data/clinmave/SOURCE.md` lists the snapshot's PubMed IDs so new ones can be judged on each refresh
- excluded rows are dropped from the matched set, so they neither fire a rule nor create a conflict
- if every matched row is excluded, the result is `not_available` and the statement names the phenotypes responsible
- `matchedData` records `assayScopeExcludedRowCount`, `assayScopeExcludedPhenotypes` and `assayScopeExcludedPublications`

Rationale and the per-publication judgements are in `functional-data-design.md` section 6.1.

### Current Functional Class Mapping

Observed ClinMAVE functional classes in the retained dataset are:

- `Functionally normal`
- `Gain-of-function`
- `Loss-of-function`

Current interpretation:

- `Functionally normal` -> normal
- `Gain-of-function` -> GOF
- `Loss-of-function` -> LOF

### Current Gene Role Policy

Genes resolve to oncogene or tumor suppressor gene using the OncoKB Cancer Gene List. Dual-role (`ONCOGENE_AND_TSG`) genes need `tumorType` to resolve the functional direction; without a resolvable tumor type the result is `not_available`. `GATA3` is currently the only dual-role gene with a tumor-type mapping:

- oncogene contexts: `Peripheral T-Cell Lymphoma`, `T-Cell Acute Lymphoblastic Leukemia`, `Hodgkin Lymphoma`, `Neuroblastoma`, `T-Cell Lymphoblastic Lymphoma`
- tumor suppressor gene contexts: `Breast Cancer`, `Urothelial Carcinoma`, `Bladder Carcinoma`, `Renal Cell Carcinoma`, `Parathyroid Carcinoma`
- any other tumor type: no functional rule is applied and the result is `not_available`

### Current Rule Mapping

- oncogene + `Gain-of-function` -> `OS2`, score `4`
- tumor suppressor gene + `Loss-of-function` -> `OS2`, score `4`
- oncogene + `Functionally normal` -> `SBS2`, score `-4`
- tumor suppressor gene + `Functionally normal` -> `SBS2`, score `-4`
- oncogene + `Loss-of-function`, where the queried variant's most severe consequence is `stop_gained` or `frameshift_variant` -> `SBS2`, score `-4`. A truncated protein cannot be constitutively activating, so the variant shows no oncogenic effect
- oncogene + `Loss-of-function`, any other consequence -> score `0`, `applied`. A missense loss-of-function measures reduced activity, which is weaker ground for asserting no oncogenic effect
- tumor suppressor gene + `Gain-of-function` -> score `0`, `applied`
- conflicting ClinMAVE classifications among the matched rows that the assay-scope table admits (exact or protein-level) -> score `0`, `applied`

### Current Availability Semantics

- `not_available` when annotation failed
- `not_available` when no gene symbol was resolved and the GRCh38 coordinate matches nothing in the supplement (when it does match, the gene is taken from the matched rows)
- `not_available` when no MANE transcript HGVS representation was resolved and the GRCh38 coordinate matches nothing in the supplement
- `not_available` when the gene is not in the retained ClinMAVE panel
- `not_available` when the gene is supported but the variant is not found
- `not_available` when matched rows exist but the assay-scope table excludes all of them
- `not_available` when tumor-type context is required but missing or unresolved
- `applied` when a ClinMAVE row is found and evaluated, including score `0` outcomes
- `applied` when matched ClinMAVE rows are found but contain conflicting classifications, in which case the statement explains that no functional rule is applied

### Current Data Access Strategy

- ClinMAVE gene CSVs are read directly from their compressed files, lazily, one gene at a time, on first use; the main cache and the supplement are indexed together for a gene present in both
- the assay-scope table is parsed once on first use and cached for the life of the process
- the supplement's GRCh38 coordinate index is built once on first use and cached for the life of the process
- parsed rows are cached in memory for the life of the process
- the pipeline does not preload all retained ClinMAVE files at startup

## OM1 Pipeline

### Purpose

The OM1 pipeline evaluates whether a localized protein-altering variant falls within a curated critical and well-established functional domain.

### Current Data Source

- local CSV: `data/om1_clingen_domains_seed.csv`
- source provenance: ClinGen CSPEC, materialized into a local MANE-anchored working table by `app/services/utilities/clingen_om1_seed_builder.py` for the OncoKB oncogene/TSG genes; ranges stated in prose that the builder cannot parse are kept in `data/om1_clingen_extracted_ranges.csv` and re-verified against the current ClinGen text on every build

### Current Data Access Strategy

- the service loads released OM1-ready rows from the bundled CSV on first use
- only rows with `rowStatus=ready` participate in runtime evaluation
- genes represented only by non-ready inventory rows are treated as unavailable, not neutral
- unreadable or missing local CSV data is treated as pipeline unavailability rather than as score `0`

### Current Match Policy

- matching is gene- and MANE-transcript-specific
- the pipeline requires a MANE Select transcript consequence from annotation
- eligible event types are localized protein-altering consequences currently represented as `substitution`, `deletion`, `insertion`, `duplication`, or `delins`
- substitutions use the resolved protein residue position
- localized in-frame events use the resolved protein residue span, preferring parsed `p.HGVS` event bounds and falling back to `proteinStart` and `proteinEnd`
- truncating and other non-localized event types are not eligible for the current OM1 rule and therefore evaluate to score `0` when annotation is otherwise sufficient
- excluded residues are supported by the row schema and suppress OM1 when the localized event overlaps one of those explicitly excluded positions

### Current Rule Mapping

- `OM1`, score `2`: localized MANE protein event overlaps a curated critical-domain interval in the local ClinGen table
- else score `0`

### Current Availability Semantics

- `not_available` when annotation failed
- `not_available` when the normalized gene symbol is unavailable
- `not_available` when the local OM1 domain table is missing or unreadable
- `not_available` when the gene has no released `rowStatus=ready` ClinGen domain rows in the local table
- `not_available` when no MANE Select transcript consequence is available
- `not_available` when an otherwise eligible localized protein event lacks a resolvable residue position or span
- `applied` score `0` when annotation and local OM1 data were sufficient but the current rule did not fire

## OP2 Pipeline

`OP2` is implemented as a small curated tumor-type-aware evidence block.

### Current Rule Basis

`OP2` criterion:

- somatic variant in a gene in a malignancy with a single genetic etiology

The current implementation intentionally treats this as a small curated exception table rather than as a broad inferred rule.

### Current Data Shape

The rules table currently lives at `data/op2_rules.csv` with columns:

- `tumorType`
- `geneSymbol`
- `maneProteinHgvs`

Current seed rows are intentionally small and representative.

### Current Match Semantics

- `tumorType` is required
- `geneSymbol` is required
- `maneProteinHgvs` is optional
- if `maneProteinHgvs` is populated, the row should match only when the MANE Select transcript consequence has the same normalized one-letter protein HGVS value
- if `maneProteinHgvs` is blank, the row acts as a broad disease-plus-gene rule

Current seeded examples include:

- variant-restricted OP2 rows for canonical disease-defining protein events such as `FOXL2 p.C134W` and `BRAF p.V600E`
- a broader disease-plus-gene OP2 row for `RB1` in retinoblastoma

### Current Availability Semantics

- `not_available` when annotation failed
- `not_available` when `tumorType` is missing because tumor context is the primary entry criterion
- `not_available` when a variant-restricted OP2 row is relevant but no MANE Select protein consequence is available for matching
- `not_available` when the local OP2 rules table is missing or unreadable
- `applied` score `1` with `OP2` when a curated row matches
- `applied` score `0` when `tumorType` is present but no curated row matches

### Current Matching Notes

- OP2 uses exact equality for `tumorType` and `geneSymbol`
- variant-restricted rows use exact equality against the MANE Select transcript consequence `proteinHgvs` value in normalized one-letter form, such as `p.V600E`
- the current broad `RB1` retinoblastoma row does not require an additional mechanism-compatibility gate

## Current Overall Score Aggregation

Current overall scoring is a three-step process:

1. Evaluate each evidence pipeline independently.
2. Apply deterministic interaction rules that suppress overlapping evidence.
3. Sum only `applied` evidence scores and map the adjusted total to a final classification.

The current evidence interaction rules are:

- suppress `OS3` if `OS1` is applicable
- suppress `OM1` if `OS1` or `OS3` is applicable
- suppress `OM4` if `OS1`, `OS3`, or `OM1` is applicable
- suppress `OM3` if `OM1` or `OM4` is applicable
- suppress `OM2` if `OVS1` is applicable

Current adjusted scoring considers these evidence lanes:

- population
- computational
- hotspots
- predictive
- om1
- op2
- functional

Suppressed and `not_available` lanes do not contribute to the final numeric score.

If all evidence lanes are `not_available`, the service does not emit a synthetic zero-score classification. Instead, the overall prediction is marked unavailable with `overallScore = null`, `overallClassification = null`, a top-level `dataAbsentReason`, and a top-level `predictionStatement`. When the cause is a VEP annotation failure, the summary also includes a top-level `annotationError` (source, message, attempted queries, and per-query-form failure causes); it is `null` otherwise. The FHIR Observation is unchanged by this field.

Current score-to-classification mapping is:

- `<= -7` -> `Benign`
- `-6..-1` -> `Likely Benign`
- `0..5` -> `VUS`
- `6..9` -> `Likely Oncogenic`
- `>= 10` -> `Oncogenic`

## Current Deferred Caveats

The current implementation intentionally does not attempt to encode the full set of disease-specific, gene-specific, and expert-panel-specific caveats that appear across published interpretation frameworks. That includes population-threshold overrides, assay-strength downgrades, transcript and splicing caveats, domain-specific exceptions, and other special-case logic that often depends on narrow curation context. The current implementation therefore follows a smaller automated core rule set and will sometimes disagree with manually curated pipelines even when the high-level rule names appear aligned.

The highest-priority deferred caveats are:

- `OVS1` nuance for extreme 3' end pLOF variants, splice-driven in-frame rescue, alternative isoforms, and multi-transcript interpretation
- splicing-aware caution for protein-level criteria such as `OS1` and `OM4`, where the apparent amino-acid change may not reflect the true primary effect
- hotspot caution for truncating-variant-driven hotspots
- functional evidence downgrading when underlying studies are partial, conflicting, or otherwise insufficient to fully satisfy `OS2` or `SBS2`
- population-threshold refinement for hereditary cancer predisposition genes where gene-specific germline guidance should influence frequency cutoffs
- broader expert-panel and disease-specific exception handling for rules whose practical use depends on curated context beyond the generic logic

## Current Prediction Rendering

The prediction endpoints currently return one FHIR Observation-style object per variant, in a Bundle (also for `GET /predictOncogenicity`).

Current rendering intent:

- `Observation.code`: temporary code for oncogenicity prediction
- `Observation.issued`: timestamp when the service generated the prediction
- `Observation.extension`: custom extension carrying the originally submitted variant string in `valueString`; when `tumorType` was supplied, a second extension, `https://oncogenicity-predictor.example/fhir/StructureDefinition/tumor-type`, carries it in `valueString` (omitted otherwise; batch requests copy it onto every Observation)
- `Observation.method`: `coding[0]` identifies the algorithm (`code` `oncogenicity-predictor`) and carries its version in `coding[0].version` (e.g. `2.0.0`); `text` is a human-readable form such as `OncogenicityPredictor v2.0.0 (https://github.com/rhdolin/oncogenicity-predictor)`. Clients should read the version from `coding[0].version`, not parse the text
- `Observation.valueInteger`: overall numeric score when available
- `Observation.interpretation`: final overall classification when available
- `Observation.dataAbsentReason`: top-level unavailable-prediction signal when no evidence lanes are evaluable
- zero or more `Observation.component` entries for score-contributing evidence
- `component.code`: temporary code identifying the pipeline
- `component.valueInteger`: pipeline score for an included applied evidence lane
- `component.interpretation.coding.code`: pipeline evidence code such as `OP4`, `SBS1`, or `SBVS1`
- `component.interpretation.text`: short clinician-facing evidence statement

The FHIR projection is intentionally compact:

- include only evidence components where `status == "applied"` and `score != 0`
- omit `suppressed` lanes, `not_available` lanes, and `applied` neutral lanes with score `0`
- when no evidence lanes are evaluable, omit `valueInteger` and use top-level `dataAbsentReason` instead of forcing a numeric score/classification
- rely on `GET /summarizeEvidence` for the full audit surface, including suppression and availability details

Current serialization behavior:

- prediction endpoints omit `null` fields from the JSON response
- defaulted fields such as `resourceType="Observation"` and `status="final"` are still emitted

The final client-facing result does not embed `AnnotatedVariant` or `NormalizedVariant`. Any normalization or annotation provenance needed by the client should be surfaced through the evidence output itself, primarily through fields such as:

- `source`
- `matchedData`
- `evidenceStatement`

## Structural Variant Rules

`GET` and `POST /predictSVOncogenicity` classify a structural variant's effect on each gene it touches, separately from the scoring above. The rules are this project's own, built from published pieces ([Horak 2022](https://pubmed.ncbi.nlm.nih.gov/35101336/) OVS1, [Abou Tayoun 2018](https://pubmed.ncbi.nlm.nih.gov/30192042/) PVS1, [Riggs 2020](https://pubmed.ncbi.nlm.nih.gov/31690835/), [CGI](https://www.cancergenomeinterpreter.org/2021/genes), [PCGR thresholds](https://sigven.github.io/pcgr/articles/running.html#somatic-copy-number-variant-class-thresholds)), and are not validated. Coordinates are 0-based, half-open; the transcript is the gene's OncoKB RefSeq transcript for the build, else its MANE transcript.

1. **Possibly oncogenic: loss of function in a tumor suppressor** (OncoKB TSG or ONCOGENE_AND_TSG), when any holds:
   - VEP gives a loss-of-function term on the transcript: transcript_ablation, feature_truncation (only with coding_sequence_variant), feature_ablation, exon_loss_variant, stop_gained, frameshift_variant, splice_acceptor_variant, splice_donor_variant, start_lost;
   - a deletion removes coding sequence (whole gene, or all or part of a coding exon), at any copy number; a deletion containing the whole gene, with 5 kb on each side, needs no transcript coordinates;
   - an inversion has exactly one breakpoint between the start and stop codons, or the inverted segment contains all or part of a coding exon (an inversion with both breakpoints in the same intron doesn't count, nor does one that flips the whole gene, with 5 kb on each side, without breaking it: that gene is intact, VUS because the rules don't apply);
   - an insertion in coding sequence, or an intragenic tandem duplication (every DUP counts as tandem) that adds coding bases, shifts the frame with NMD predicted. NMD is predicted unless the frameshift is in the last exon or the last 50 nt of the penultimate exon; without the sequence, the frameshift's position stands in for the new stop codon. The number of coding bases added must be known: the exact insertion length (`SVLEN`, or, without it, a literal `ALT`), or the duplicated span.
2. **Possibly oncogenic: amplification of an oncogene** (OncoKB ONCOGENE or ONCOGENE_AND_TSG), when the gain includes all of the gene's coding sequence, its copy number is ≥ 5, and CGI's catalog lists amplification of the gene in the patient's tumor type. CGI's pan-cancer code `CANCER` doesn't count. Tumor types without CGI codes in `data/cgi_tumor_types.csv` can't satisfy this rule.
3. **VUS** otherwise, with one of three reasons: not a cancer gene; rules don't apply; not enough information (no tumor type, or no CGI codes for it, for an amplification; imprecise breakpoints that matter; unknown insertion length or copy number; no reliable transcript coordinates: none on the genomics server, or a coding start or end that falls outside the transcript's exons).

A CNV counts as a deletion when its copy number is below 2 and as a gain when above 2; at exactly 2 the rules don't apply. A DUP is a gain for rule 2 when it has a copy number.

**Deletions: no frame or NMD check.** We don't check frame or NMD for deletions, following OVS1 in the ClinGen/CGC/VICC SOP (Horak 2022), which counts any single- or multi-exon deletion in a tumor suppressor as a null variant. The SOP's caveats (caution at the extreme 3′ end, and for exon loss that leaves the rest of the protein intact) are not applied, as for simple variants. OVS1 alone gives Likely oncogenic. Two practical reasons support that choice:

- In a tumor suppressor, losing a coding exon usually disrupts function whether or not the frame is kept.
- SV breakpoints are often imprecise, so working out the frame for a deletion would often fail.

**Imprecise breakpoints:** the coordinate checks are repeated with each breakpoint moved to the ends of its `CIPOS`/`CIEND` interval. If any result differs from the result at the reported breakpoints, the gene is VUS (not enough information), even if VEP gave a loss-of-function term; otherwise the reported breakpoints are used.

**Output:** each rule is one Observation component, for every gene, like the evidence components of `predictOncogenicity`: the code is the rule (`tsg-loss-of-function` or `oncogene-amplification`), `valueBoolean` says whether it was met, and `interpretation.text` says why. When loss of function isn't met, the text gives the coordinate reason (for example, how many bases the SV lies outside the coding sequence, the smallest over the breakpoint intervals; an in-frame insertion or duplication; a frameshift without NMD predicted; both inversion breakpoints in one intron; a duplication extending beyond the transcript) followed by "VEP finds no loss of function." or, if VEP failed, that only coordinate checks were made. When there isn't enough information to tell, `dataAbsentReason` (`unknown`, with the reason as text) replaces the value. A rule that doesn't apply to the gene or the change is not met, and its text says why: the gene isn't a tumor suppressor (or an oncogene) in OncoKB; the change isn't a copy number gain (an inversion, an insertion, a deletion or copy number loss); copy number 2 is neither a loss nor a gain. When the rules don't apply, the classification text gives these reasons.

**VEP** is called only for tumor suppressors, and not for one that a deletion, duplication or inversion covers whole, with 5 kb on each side, at every end of the breakpoint intervals: the coordinate check settles those (a deletion removes the coding sequence; a duplication leaves a whole copy, so it isn't a loss of function). Transcript coordinates are fetched only when a rule tested uses them: not for a deletion, duplication or inversion containing a whole tumor suppressor, nor for the amplification rule when the copy number is unknown or below 5. If VEP fails after retries, the coordinate checks still apply and the reason says VEP was unavailable.

## Known Gaps

- some evidence policies remain intentionally narrow, especially transcript-specific functional lookups (exact match plus a missense protein-level fallback) and the small curated OP2 rule table
- many disease-specific, gene-specific, and expert-panel-specific caveats remain documented limitations rather than automated logic
- generic thresholds and rule mappings are still used in places where mature frameworks apply narrower population, transcript, domain, or assay-specific exceptions
