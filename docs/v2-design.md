# Oncogenicity Predictor v2 Design

Status: **Implemented in v2.0.0 (2026-12-04).** Deviations from this design are listed at the end of section 7.
Last updated: 2026-12-02

## 1. Purpose

This document defines **v2** of the oncogenicity predictor. The current implementation is v1 (section 4).

v2 contains:

- splicing evidence from SpliceAI: an explicit splicing check for SBP2, and splicing as a positive OP1 line (section 2)
- echoing `tumorType` in responses (section 3)
- formal versioning, including curated-data snapshots (section 4)
- deterministic candidates aimed at undercalling, each needing a go/no-go decision (section 5)

Related documents: [evidence-and-scoring.md](evidence-and-scoring.md), [architecture-notes.md](architecture-notes.md), [evaluation.md](evaluation.md).

### Summary of v2 changes

| Area | Today (v1) | v2 |
| --- | --- | --- |
| **SBP2** (−1) | Synonymous **and** phyloP < 2.0. Splicing only implicitly excluded at exon edges | Synonymous **and** phyloP < 2.0 **and** SpliceAI max delta score ≤ 0.10 (explicit, recorded in `matchedData`) |
| **OP1** (+1) | CADD ≥ 15 | CADD ≥ 15 **or** SpliceAI max delta score ≥ 0.20 (still one OP1, +1; `matchedData` records which line fired) |
| SBP1 (−1) | missense and CADD < 15 and FATHMM-XF benign/neutral | unchanged. A variant with SpliceAI ≥ 0.20 now gets OP1, which is evaluated first, so SBP1 cannot fire for it |
| **OVS1** (+8) for dual-role genes | null variant in a gene marked both oncogene and TSG requires `tumorType` to resolve; only GATA3 is mapped, so OVS1 is usually `not_available` | null variant in a dual-role gene is treated as acting through its TSG role, so OVS1 applies without `tumorType` (section 5.1) |
| OS1 / OM4 "established oncogenic" source | ClinVar somatic oncogenicity (Oncogenic / Likely Oncogenic) | ClinVar **or** a CIViC oncogenicity assertion (Accepted or Submitted; Oncogenic / Likely Oncogenic) (section 5.8) |
| Functional lane matching | exact MANE transcript HGVS only; 26-gene ClinMAVE panel | exact match, then a protein-level fallback for missense; 202-gene panel (section 5.2) |
| **Gene roles** (oncogene / TSG / both) | `data/_Dict_Gene.csv` role columns, compiled from several sources with untracked provenance | OncoKB Cancer Gene List (`data/OncoKB_CancerGeneList.tsv`), with a provenance manifest; affects OVS1, OM2, and the functional lane (section 5.1) |
| Other evidence lanes | — | unchanged, unless further section 5 items are adopted |
| Score → classification thresholds | — | unchanged |
| `tumorType` in responses | not echoed | echoed in `/summarizeEvidence` and as a FHIR extension |
| Versioning | none formal | `v1.0.0` tag, single version constant, changelog, curated-data snapshot dates |

## 2. Splicing Evidence (SpliceAI)

### Framework definitions

Horak et al. 2022 (Table 3) defines SBP2 verbatim as: "A synonymous (silent) variant for which splicing prediction algorithms predict no impact to the splice consensus sequence nor the creation of a new splice site AND the nucleotide is not highly conserved." (Verified 2026-12-03 against the PMC full text, PMC9081216.)

Horak's OP1 is "all utilized lines of computational evidence support an oncogenic effect", and it names splicing impact as one of those lines. v1 has no splicing predictor feeding OP1; CADD includes splicing among its inputs, but not reliably.

### Current SBP2 behaviour

See [predictive.py](../app/services/evidence/predictive.py).

- SBP2 (−1) fires when VEP `most_severe_consequence` is exactly `synonymous_variant` and `phyloP100wayVertebrate < 2.0`. Missing phyloP makes SBP2 unevaluable.
- The phyloP cut-off of 2.0 is not from Horak, which says only "not highly conserved". It is kept unchanged in v2.
- **There is an accidental partial splicing check.** VEP ranks `splice_region_variant` and the newer splice sub-terms (e.g. `splice_donor_5th_base_variant`) as more severe than `synonymous_variant`. A synonymous change within a few bases of an exon boundary therefore never reaches SBP2.
- **The remaining gap** is synonymous changes deeper in the exon that still affect splicing, by creating a cryptic splice site or disrupting an exonic splicing enhancer.
- The partial check is an artifact of VEP's severity ordering. Nothing in `matchedData` records that splicing was considered.

### v2 SBP2 rule

SBP2 applies only if all of the following hold:

- the variant is synonymous
- phyloP < 2.0
- **SpliceAI max delta score ≤ 0.10**

The 0.10 cut-off is the published ClinGen SVI value for "no splicing impact" (Walker et al. 2023).

When SpliceAI is unavailable for a synonymous variant, SBP2 falls back to today's behaviour, and `matchedData` records that the splicing check was absent.

### v2 OP1 splicing line (decided 2026-12-02)

OP1 (+1) applies if **CADD ≥ 15 or SpliceAI max delta score ≥ 0.20**.

- 0.20 is the published ClinGen SVI cut-off supporting a splicing effect (Walker et al. 2023).
- It is still a single OP1 worth +1. `matchedData` records which line fired: CADD, SpliceAI, or both.
- OP1 is evaluated before SBP1, so a missense variant with a predicted splicing effect gets OP1 rather than the benign SBP1.
- When SpliceAI is unavailable, OP1 uses CADD alone, as in v1.
- **Not adopted:** applying OVS1 (+8) to strongly predicted splice disruption outside the canonical ±1/2 sites. The Horak reference does this for some PTEN and RB1 5th-base donor variants, but it would let a prediction drive the strongest criterion.

Why this has limited effect, from the 22 splice-region, 5th-base, synonymous, and intronic variants in the v1 outputs:

- About half already get OP1 through CADD.
- The TP53 splice-region variants with very low CADD (1.6–3.5), which the reference calls Likely Oncogenic, would gain +1 but stay Likely Benign. Their shortfall is far larger than one point.

### SpliceAI via VEP

- Ensembl VEP REST returns SpliceAI scores when the request adds `SpliceAI=1` (confirmed 2026-12-01). Our production call does not request it today.
- Returned fields:
  - delta scores (0–1) for acceptor gain/loss and donor gain/loss: `DS_AG`, `DS_AL`, `DS_DG`, `DS_DL`
  - the matching position offsets: `DP_AG`, `DP_AL`, `DP_DG`, `DP_DL`
- Published cut-points on the maximum delta score:
  - SpliceAI authors: 0.2 (high recall), 0.5 (recommended), 0.8 (high precision)
  - ClinGen SVI (Walker et al. 2023): ≤ 0.10 to support "no splicing impact", ≥ 0.20 to support a splicing effect
- **Coverage (confirmed 2026-12-03 with evaluation variants):** VEP returns SpliceAI scores for SNVs, 1-base insertions/duplications, and short deletions. It returned none for a 5-base or a 15-base deletion. This is consistent with Illumina's precomputed set: all SNVs, 1-base insertions, and deletions up to 4 bases.
  - SBP2 applies only to synonymous SNVs, so it is unaffected.
  - Larger indels get no SpliceAI score, so the OP1 splicing line does not apply to them and OP1 uses CADD alone, as in v1.

### Implementation outline

- Add `SpliceAI=1` to the existing VEP request in [variant_annotator.py](../app/services/annotation/variant_annotator.py).
- Extract the delta scores into `computationalAnnotation`, e.g.:

  ```json
  "spliceAi": { "dsAg": 0.0, "dsAl": 0.0, "dsDg": 0.0, "dsDl": 0.0, "maxDeltaScore": 0.0 }
  ```

- In the predictive lane, add the SpliceAI condition to SBP2 and record `maxDeltaScore` (or its absence) in `matchedData`.
- In the computational lane, add the SpliceAI ≥ 0.20 line to OP1 and record which line fired.
- Check whether `SpliceAI=1` noticeably increases VEP response time.

**Implemented (2026-12-04).** As outlined above. Details: scores are taken from the first prioritized transcript row carrying them (MANE Select first), as for CADD; if CADD is missing but SpliceAI ≥ 0.20, OP1 still applies (otherwise a missing CADD remains `not_available`, as in v1); `matchedData.sbp2SplicingCheck` records `no_predicted_impact`, `predicted_impact`, or `spliceai_unavailable`. Response time: cold VEP requests were slow with or without SpliceAI (12–23 s); warm requests took 0–1.3 s longer with `SpliceAI=1`, so no meaningful increase.

### Expected effect

Small on evaluation metrics:

- SBP2: the three reference sets contain only two synonymous variants in total.
- OP1 splicing line: adds at most +1, only where CADD < 15 and SpliceAI ≥ 0.20, and is not expected to change classifications of the known splice-variant undercalls.

Both changes are about matching the framework, not moving metrics.

## 3. Echo `tumorType` in Responses

**Problem.** The optional `tumorType` input influences evidence. GATA3's role resolution in the predictive and functional lanes depends on it, and OP2 requires it. But it is not echoed in any response:

- it is passed into the lanes in `prediction_builder.py`, but not stored on `OncogenicityPredictionSummary`
- so `GET /summarizeEvidence` does not show it
- and the FHIR Observation carries only the submitted variant

A reader cannot tell what tumor-type context a result was computed under.

**Change (option A: custom extension).**

1. Add `tumorType` (optional) to `OncogenicityPredictionSummary`, so `GET /summarizeEvidence` echoes it. The FHIR builder is a projection of the summary, so the value must live there first.
2. In the FHIR Observation, add a second top-level extension following the existing submitted-variant pattern:

   ```json
   "extension": [
     {
       "url": "https://oncogenicity-predictor.example/fhir/StructureDefinition/submitted-variant",
       "valueString": "NM_004119.3:c.2073T>G"
     },
     {
       "url": "https://oncogenicity-predictor.example/fhir/StructureDefinition/tumor-type",
       "valueString": "Breast Cancer"
     }
   ]
   ```

3. Omit the extension when no `tumorType` is supplied. This is consistent with the existing omission of `null` fields.
4. Batch `POST /predictOncogenicity`: copy the top-level `tumorType` onto every Observation in the Bundle, so each Observation stands alone.
5. Keep it out of `Observation.component`, which is reserved for score-contributing evidence.
6. Add tests for both the present and absent cases.

**Deferred (option B).** A standards-aligned representation: a coded `valueCodeableConcept` (e.g. OncoTree, NCIt, or SNOMED CT) placed where the Genomics Reporting IG expects condition context. This needs decisions on the code system and profile.

## 4. Versioning

**Problem.** The algorithm has no formal version:

- there are no git tags
- FastAPI reports `0.1.0` ([main.py](../app/main.py))
- the FHIR `Observation.method` text hard-codes "OncogenicityPredictor v1" ([observation_builder.py](../app/services/fhir/observation_builder.py))
- the docs call the current rules "v1" informally

A result cannot be reliably tied to the rules that produced it.

**Versioning rule.** Semantic versioning, keyed to *scoring behaviour*. Scores move on most data refreshes, so a score change on its own is not major; what makes it major is a change in the reasoning behind the score. (Reworded 2026-12-29; the original rule made "any change that can alter a score" major, which in practice made almost every refresh a major release.)

| Bump | When | Example |
| --- | --- | --- |
| Major (v1 → v2) | A change that breaks existing API clients, or a change in how a lane fundamentally decides: new or retired evidence criteria, a different basis for applying one, or a revised scoring threshold | The SBP2 splicing check; the OP1 splicing line |
| Minor (1.0 → 1.1) | Scoring changes within an existing approach; output or API additions; curated data refreshes (see below) | Echoing `tumorType`; a ClinMAVE refresh |
| Patch (1.0.0 → 1.0.1) | Bug fixes with no intended scoring change, and docs | — |

**Lock in v1 when coding starts:** tag the then-current `main` commit as `v1.0.0`. The existing evaluation outputs serve as the v1 baseline. They are not rerun, because the commits since they were produced (SPDI support, Swagger UI, test updates) did not change scoring.

**Single source of truth for the version.** One constant in code (e.g. `ALGORITHM_VERSION = "2.0.0"`), used by:

- the FastAPI `version`
- the FHIR `Observation.method`: a structured `coding` carrying the version, plus the human-readable `text` (replacing the hard-coded "v1"):

  ```json
  "method": {
    "coding": [{
      "system": "https://oncogenicity-predictor.example/fhir/CodeSystem/temp-codes",
      "code": "oncogenicity-predictor",
      "display": "OncogenicityPredictor",
      "version": "2.0.0"
    }],
    "text": "OncogenicityPredictor v2.0.0 (https://github.com/rhdolin/oncogenicity-predictor)"
  }
  ```

  Clients read the version from `method.coding[0].version`, not by parsing `method.text`.
- a new `algorithmVersion` field on the internal summary, shown in `GET /summarizeEvidence`
- the `GET /` and `GET /health` responses
- evaluation output metadata

**Curated data snapshots.** Refreshing a curated data source can change scores without any code change. The sources are ClinMAVE, the Cancer Hotspots workbook, the OM1 domain table, OP2 rules, and the gene-role dictionary. Treating every refresh as a major version would be too heavy for routine data updates. Proposed policy:

- record a **snapshot date** (and the source's own version, where one exists) for each curated source, in its manifest and in `matchedData`
- a data-only refresh is a **minor** version bump, with a changelog entry naming the source and snapshot date
- code changes to scoring logic remain **major**, per the rule above

**Keeping snapshots fresh.** Snapshots buy reproducibility at the cost of upkeep, so refreshing must not depend on memory:

1. **One refresh command.** A single script (e.g. `python -m app.services.utilities.refresh_data`) runs every source's downloader (ClinMAVE, CIViC assertions, OncoKB list, others where possible). It includes only plain downloads; sources that need further processing, such as the ClinGen OM1 domain builder, are excluded so the monthly process can run unattended and updates each manifest's snapshot date.
2. **Scheduled refresh with review.** A monthly GitHub Actions job runs the refresh command. If any data changed, it opens a pull request with the data diffs and a draft changelog entry, to be reviewed and merged as a minor version. If nothing changed, nothing happens.
2a. **Sanity gate (decided 2026-12-04).** Each downloader validates new data before writing it: expected columns present, not empty, and no more than 20% fewer rows (or genes) than the previous snapshot; for ClinMAVE also per gene, and the panel size is checked before any file is removed. On failure, the previous data is kept and the source is marked failed (job fails, GitHub emails Bob), so an unannounced upstream format change cannot reach a pull request as a quiet loss of evidence. The pull request summary lists every source's size before and after. The workflow never approves or merges; a branch-protection rule requiring review on `main` is recommended as a hard guarantee.
3. **Visible staleness.** `GET /health` and `GET /summarizeEvidence` report each source's snapshot date. Optionally, the service flags any source older than a set age (e.g. 90 days).
4. **Sources that can't be automated.** Some sources may need a manual step, e.g. the static Cancer Hotspots workbook. For these, the scheduled job's pull request includes a reminder to check and refresh them by hand. (The OncoKB list turned out to be downloadable from OncoKB's public API without a key, so it is automated; 2026-12-04.)
5. **Manifest format (implemented 2026-12-04).** Each source keeps a machine-readable manifest next to its data, `<file>.manifest.json` (ClinMAVE: `download-manifest.csv` plus a generated `SOURCE.md`), with source URL, snapshot date, source version where one exists, and checksum, so the service can read snapshot dates. Writers only rewrite data whose content changed, keeping the previous snapshot date otherwise, so a refresh with no new data leaves the repository unchanged and the scheduled job opens no pull request.

**Data size.** ClinMAVE is the only large curated dataset: the per-gene CSVs total ~231 MB. Store them gzip-compressed (`variants.<GENE>.csv.gz`, ~12 MB total; done 2026-12-04) and have the functional lane read the compressed files directly, so clones, deploys, and refresh history stay small. Revisit Git LFS only if the data grows substantially.

**v2.0.0 contents:**

- the SBP2 splicing check and the OP1 splicing line (section 2)
- the `tumorType` echo (section 3)
- the version plumbing and snapshot dates above
- any section 5 items adopted

**One version at a time.** v2 replaces v1 on Render, with no side-by-side running and no feature flag. v1 remains recoverable from the `v1.0.0` tag.

**Docs.**

- Add a `CHANGELOG.md` at the repo root as the source of truth, with one entry per release, newest first. Link it from the README's Documentation list.
  - Use the "Keep a Changelog" style, with scoring changes listed separately so consumers such as the MTB app can spot them:

    ```markdown
    # Changelog

    ## [2.0.0] - YYYY-MM-DD
    ### Scoring changes
    - SBP2 now also requires SpliceAI max delta score ≤ 0.10 (no predicted splicing impact).
    - OP1 now also applies when SpliceAI max delta score ≥ 0.20 (predicted splicing effect), in addition to CADD ≥ 15.
    - OVS1 now applies to null variants in dual-role (oncogene and TSG) genes without requiring `tumorType`.
    ### API / output changes
    - FHIR Observation: new `tumor-type` extension when `tumorType` is supplied.
    - `Observation.method` now has a `coding` whose `version` carries the predictor version (e.g. `2.0.0`); `method.text` also shows the full version.
    - `/summarizeEvidence`: new `tumorType` and `algorithmVersion` fields; new `annotationError` field giving the cause when VEP annotation fails.
    - VEP calls are retried on timeouts, network errors, 429, and 5xx, honoring `Retry-After`.
    ### Data
    - Gene roles now come from the OncoKB Cancer Gene List (download date YYYY-MM-DD), replacing the previous dictionary roles.
    - OS1/OM4: CIViC oncogenicity assertions (Accepted or Submitted; Oncogenic / Likely Oncogenic) now count as established oncogenic, alongside ClinVar.
    - Functional lane: protein-level matching fallback for missense variants; ClinMAVE panel expanded from 26 to 202 genes.
    - ClinMAVE snapshot: YYYY-MM-DD.

    ## [1.0.0] - YYYY-MM-DD
    - Initial versioned release (the current algorithm).
    ```

- Create a **GitHub Release** for each version tag (`v1.0.0`, `v2.0.0`, …), using the matching `CHANGELOG.md` entry as the release notes. Releases appear in the repo sidebar and can be watched, so they are the easiest way for others to notice a new version.
- Optionally, link the changelog from the Swagger page description.
- `docs/evidence-and-scoring.md` is updated to describe v2 at release. The v1 text remains available at the `v1.0.0` tag.

## 5. Undercalling Candidates

Undercalling is the dominant error in the [2026-09-22 evaluation review](../evaluation/output/evaluation-review-2026-09-22.md): oncogenic reference variants fall to VUS. The items below are deterministic candidates for v2. Each is a **consideration, not yet a commitment**, and needs its own go/no-go decision. Any adopted item that changes scoring is part of the v2 evaluation.

### 5.1 Gene-role gaps that block OVS1 (+8)

OVS1 requires a resolved tumor suppressor role from `data/_Dict_Gene.csv`. The dictionary has 572 TSG-only, 634 oncogene-only, and 64 "both" genes. Several genes behind the largest OncoV1Manual undercalls cannot reach OVS1:

| Gene(s) | Dictionary role | Effect today |
| --- | --- | --- |
| XRCC2, NBN, FANCL, BRIP1, EPHA7, ANKRD11 | none | OVS1 cannot fire, so null variants typically stay at OP4 (+ OP1) → VUS |
| BARD1 (and every other "both" gene) | oncogene **and** TSG | Treated as dual-role, requiring `tumorType` to resolve. Only GATA3 has a tumor-type mapping, so OVS1 is `not_available` |

Candidate changes:

- **Dual-role policy: adopted for v2 (2026-12-02).** For OVS1 specifically, a null variant in a "both" gene is treated as acting through its TSG role, since loss of function is the TSG mechanism. Tumor-type resolution still applies to rules where direction matters (e.g. functional, OM2). Measured effect on current undercalls: 1 rescue (BARD1, OncoV1Manual).
  - **Clarified (2026-12-04):** if a supplied tumor type explicitly maps the gene to oncogene (today only GATA3, e.g. Hodgkin Lymphoma or T-ALL), OVS1 is not applied; the policy only removes the "requires tumorType" blocker. Implemented 2026-12-04 (`matchedData.ovs1RoleBasis = "dual_role_policy"`).
- **Fill role gaps from the OncoKB Cancer Gene List.** **Status (2026-12-03): adopted. OncoKB has given permission to use the list.**
  - The list is already used by the MTB app. Its `Gene Type` column maps directly to our roles: `ONCOGENE` → oncogene, `TSG` → TSG, `ONCOGENE_AND_TSG` → both (OVS1 via the dual-role policy). `NEITHER`, `INSUFFICIENT_EVIDENCE`, or blank → no role.
  - **No conditions attached** to OncoKB's permission.
  - **Provenance:**
    - **Done (2026-12-04):** downloaded from OncoKB's public API (`/api/v1/utils/cancerGeneList.txt`), data version v7.8 (2026-11-25), 860 oncogene/TSG/both genes; manifest `data/OncoKB_CancerGeneList.tsv.manifest.json`; downloader `app/services/utilities/oncokb_gene_list.py`. Compared with the MTB app's copy used for the 2026-12-03 builds, it adds roles for FOXO4 (TSG) and FSTL3 (oncogene). FOXO4 was added to the ClinMAVE panel (now 202 genes) and both genes to the OM1 table (no ClinGen spec); neither reaches the hotspot supplement threshold. The MTB app should move to the same file (section 12).
    - Store the file unmodified as `data/OncoKB_CancerGeneList.tsv`, the same name as in the MTB app, so its source is clear from the name.
    - Add a small manifest next to it recording the source URL, download date, and OncoKB data version (if shown on the download page). Also record a checksum of the file, so any later edit is detectable.
    - Surface the snapshot date in `matchedData` wherever a role drives a rule, per the curated-data snapshot policy (section 4).
    - A refresh means re-downloading, updating the manifest, and adding a changelog entry (minor version).
  - Expected effect, from the earlier OVS1 analysis:
    - OncoKB classifies 11 of the 12 rescue-side genes as TSG and EPHA7 as both, so roughly 14 rescues (TERT is an oncogene, so its 1 drops out)
    - about 1 new overcall (MAGI2, listed as TSG); the other overcall-side genes are oncogenes or insufficient evidence
    - nearly all of this is in OncoV1Manual, which tends to overcall, so the true gain is probably smaller
  - **Decided (2026-12-03): OncoKB roles replace the existing dictionary roles**, giving a single defensible source of truth.
    - The `Oncogene` / `TSG` columns of `data/_Dict_Gene.csv` are no longer used for roles (implemented 2026-12-04; the file was removed from the repository and remains available at the `v1.0.0` tag). Genes not in the OncoKB list, or listed as `NEITHER`, `INSUFFICIENT_EVIDENCE`, or blank, have no role.
    - This affects every rule that uses gene roles (OVS1, OM2, functional lane), not just the gaps. Its full effect appears in the v2 evaluation.
    - GATA3 is `ONCOGENE_AND_TSG` in OncoKB, consistent with its existing tumor-type mapping, which stays for the rules where direction matters.
  - Alternatives reviewed before permission was granted: CancerMine, IntOGen, UniProt keywords, NCG7 (site down). None offered a simple curated one-role-per-gene list.
- The provenance of the current dictionary's role columns should also be documented.

### 5.2 Functional lane coverage (weakest lane, mostly too low)

Horak: 35 downward vs 5 upward functional disagreements. ClinMAVE coverage in our snapshot is limited to 26 genes, and matching uses only exact MANE transcript HGVS.

Candidate changes:

- **Protein-level matching fallback: adopted (2026-12-03).** For missense variants, a different nucleotide change producing the same amino-acid change matches the ClinMAVE result.
  - **Order:** try the existing exact MANE transcript HGVS match first. Only if that finds nothing, match on gene plus protein change (e.g. `p.Arg175His`, parsed from the ClinMAVE `Identifier`).
  - **Same transcript:** the ClinMAVE row's transcript accession (ignoring version) must equal our MANE Select transcript, so residue numbering is comparable.
  - **Scope:** missense substitutions only. Synonymous, truncating, and indel variants keep exact matching only.
  - **Multiple rows:** if several ClinMAVE rows share the protein change (different nucleotide changes or datasets), apply the existing rule: agreeing classifications are used; conflicting classifications give score 0, applied.
  - **Provenance:** `matchedData` records the match type (`exact` or `protein`) and the matched ClinMAVE identifiers.
  - **Measured yield on current undercalls:** 0 of 6 (see below). The value is broader real-world coverage, not current metrics.
- **Expand the ClinMAVE gene panel: adopted (2026-12-03).** ClinMAVE reports functional evidence for ~2.1 million variants across **821 genes** (NAR 2026). v1 retained 26 hand-picked genes, with the selection reason not recorded.
  - **New panel rule:** every ClinMAVE gene that has an OncoKB `ONCOGENE`, `TSG`, or `ONCOGENE_AND_TSG` role, giving 201 genes (107 / 84 / 10). It includes all 26 v1 genes. The rule does not depend on the evaluation lists, and it limits the lane to genes where OS2/SBS2 can resolve a direction.
  - **Data update:** `data/clinmave/` was refreshed on 2026-12-03 with all 201 genes, re-downloading the original 26 so the whole panel shares one snapshot date. The downloader rewrote `genes.txt` and `download-manifest.csv` as usual.
  - **Implemented (2026-12-04):** files are stored as `variants.<GENE>.csv.gz` and read directly by the functional lane; `genes.txt` is deleted; the downloader applies the panel rule itself (OncoKB roles ∩ ClinMAVE genes), checks that requested genes exist in ClinMAVE, records per-gene snapshot dates and checksums in `download-manifest.csv`, removes files for genes that leave the panel, and generates `SOURCE.md`. With OncoKB v7.8, the panel is 202 genes (FOXO4 added; snapshot 2026-12-04, other genes 2026-12-03).
  - **Interim state:** the functional lane treats any gene with a `variants.<GENE>.csv.gz` file as covered, so the new genes are active now. Their roles still come from `_Dict_Gene.csv` until the OncoKB role switch (5.1) is implemented, so some will return `not_available` (no role) until then.
  - **Follow-ups for implementation:**
    - **Drop `genes.txt` (decided 2026-12-03).** It is not read at runtime and duplicates the manifest. Stop the downloader writing it, delete the file, and make `download-manifest.csv` plus `SOURCE.md` the record of the panel.
    - Add `data/clinmave/SOURCE.md` recording the selection rule, download date, OncoKB file and date used, and gene count.
    - Make the downloader check that a requested gene exists in ClinMAVE before starting an export. Today it waits out timeouts for missing genes.
    - Update the README, `docs/architecture-notes.md`, and `docs/evidence-and-scoring.md`, which still list the 26-gene panel and call `genes.txt` the source of truth.
- **Measured yield on current undercalls (2026-12-02): 0 of 26 missense undercalls rescued.**
  - **Protein-level matching** (genes already in the panel): 0 of 6. Three have conflicting ClinMAVE classifications (score 0); three are absent from ClinMAVE.
  - **Panel expansion:** 0 of 20.
    - ClinMAVE has no data for 7 of the 9 genes involved (EZH2, FLT3, RB1, STK11, IDH2, BRIP1, FGF23), covering 18 of the 20 variants.
    - MAP2K1 is in ClinMAVE but lacks the variant.
    - RHOA has conflicting classifications.
  - These items may still help variants outside the current reference sets, but they will not move the current undercall metrics. The existing downloader ([clinmave_downloader.py](../app/services/utilities/clinmave_downloader.py)) supports per-gene refresh.
- **ClinMAVE update cadence is unknown.** No version numbers, changelog, or update schedule could be found (2026-12-01). Its data derives from MaveDB, which updates continuously. Our snapshot was committed on 2026-09-15, and the manifest records no download date or ClinMAVE version.
  - **Action (Bob):** check with the ClinMAVE authors how often ClinMAVE is updated, and whether it has releases or versions we can cite. **Emailed the ClinMAVE team 2026-12-03.** Answered 2026-12-05 and 2026-12-21: maintenance continues but no fixed release schedule and no citable version, so snapshot dates in `download-manifest.csv` remain the only version record. Correspondence is recorded in `functional-data-design.md` section 8.
- **Assay-scope filtering and a supplement cache: adopted (2026-12-29).** Two changes, both specified and measured in [functional-data-design.md](../functional-data-design.md): matched ClinMAVE rows are filtered through `data/clinmave_assay_scope.csv`, which records per publication what each study's results may be used for, and the lane reads a second cache at `data/clinmave_supplement/` holding genes ClinMAVE does not cover (currently TERT and IDH1, sent by the ClinMAVE team). See that document for the per-publication judgements, the measured cache-wide effect, and what remains open.
- **CIViC functional evidence items: not adopted (2026-12-03).** The functional lane continues to use ClinMAVE only. (CIViC *oncogenicity assertions* are adopted separately, for the predictive lane; see 5.8.) Background: CIViC (CC0) curates per-publication **evidence items**. Its *Functional* type records a finding (Gain of Function, Loss of Function, Unaltered Function, Dominant Negative, Neomorphic, Unknown) with an evidence level, star rating, and citation. Example: [EID12972](https://civicdb.org/evidence/12972), ARAF S214F, Gain of Function, level B, 5 stars, which would map to OS2 for an oncogene. Reasons, checked via the CIViC API on 2026-12-01:
  - **Coverage is tiny:** only **181** accepted functional evidence items exist across all genes, far fewer than ClinMAVE's panel. Expected yield for the functional lane is a handful of matches at most.
  - **Labels don't always fit our mapping.** E.g. [EID9285](https://civicdb.org/evidence/9285) labels TP53 P250L "Gain of Function" while describing dominant-negative activity. Under our current rules, gain of function in a TSG scores 0. Mixed labels would need case-by-case handling.
  - **Matching would be clean.** CIViC variants carry ClinGen Allele Registry IDs, which our normalizer already obtains (`identifiers.caid`).

### 5.3 OM1 domain coverage

In OncoV1Manual, OM1 disagreements are entirely downward (58 vs 0). Only rows with `rowStatus=ready` are used, covering a limited set of genes.

**How the table is built.** `data/om1_clingen_domains_seed.csv` is generated automatically by [clingen_om1_seed_builder.py](../app/services/utilities/clingen_om1_seed_builder.py), with no manual curation:

1. it downloads released ClinGen CSPEC specifications
2. it extracts PM1/OM1 residue ranges from the rule text by pattern matching
3. it adds MANE transcripts
4. it marks rows `ready` only where a range was extracted

v1 ran it only for the 26 ClinMAVE genes, because its default gene list is `data/clinmave/genes.txt`.

**Re-run on the OncoKB gene list: adopted (2026-12-03).** The builder was run for all 858 OncoKB oncogene/TSG/both genes (887 rows):

| rowStatus | Genes |
| --- | ---: |
| `ready` | 9 (BRAF, HRAS, KRAS, NRAS, PTEN, TP53, plus new RIT1, RRAS2, SOS1) |
| `missing_boundaries` | 29 |
| `clingen_spec_not_released` | 15 |
| `no_clingen_spec_found` | 806 (incl. FLT3, EZH2) |

- All previously `ready` rows are unchanged. The only other differences from v1 reflect ClinGen updates: ATM and NF1 specs are now released but without extractable ranges, and SMAD4 now has an unreleased spec.
- **Limitation:** ClinGen CSPEC specifications come from expert panels that mostly cover germline genes (hereditary cancer, RASopathies). Most somatic drivers have none, so ClinGen alone cannot fill OM1 for genes like FLT3 or EZH2.
- **Follow-ups:**
  - give the builder its own gene list, the OncoKB roles, instead of `data/clinmave/genes.txt`, which is being dropped (5.2). **Done (2026-12-04):** default scope is the OncoKB oncogene/TSG/both genes (860 with v7.8). Every build re-applies `data/om1_clingen_extracted_ranges.csv`, only where the current ClinGen text is identical to the stored text and every number verifies; otherwise it flags the gene, keeps the `missing_boundaries` row, and exits with status 1. It writes `data/om1_clingen_domains_seed.csv.manifest.json`. The 2026-12-04 rebuild reproduced the 2026-12-03 table exactly, plus `no_clingen_spec_found` rows for FOXO4 and FSTL3 (953 rows, 18 ready genes, 77 extracted rows applied, no flags)
  - the builder is **not** part of the monthly refresh (decided 2026-12-03). It transforms ClinGen text, can fail silently if ClinGen rewords a spec, and so is run on demand with its output reviewed. Its snapshot date is recorded like other curated sources

**Further options (not yet decided):**

- **B. AI-assisted extraction for the `missing_boundaries` genes: done (2026-12-03).**
  - Of the 29 genes, 18 specs state no ranges, so there was nothing to extract.
  - **Extracted for 9 genes, 77 rows:** CTLA4, DICER1, HNF1A, MAP2K1, MAP2K2, NF1, PTPN11, RAF1, RUNX1. Stored in [data/om1_clingen_extracted_ranges.csv](../data/om1_clingen_extracted_ranges.csv) and merged into the OM1 table. Ready genes went from 9 to 18.
  - **Verified automatically:** every residue number written appears in the ClinGen rule text for that rule. No manual curation. Existing rows are unchanged.
  - **Strengths:** all stated strengths (Strong, Moderate, Supporting) were included, consistent with the builder, which does not filter by strength. Each row's strength is recorded in `notes`. OM1 scores the same (+2) regardless.
  - **Not extracted:**
    - JAK3: the rule names specific alleles (R651W, C759R), not a domain
    - RAF1 "exon 14, exon 17": no residue range stated (its AA 251–266 range is included)
    - HNF1A promoter regions: not protein positions
    - VHL: ranges only in a supplementary table, not the rule text
  - **Caveat:** several of these specs were written for non-cancer diseases (e.g. HNF1A for monogenic diabetes, CTLA4 for immunodeficiency, RUNX1 for an inherited platelet disorder). Their residues are functionally critical, but defined for germline pathogenicity.
  - **Simulated effect on the evaluation:** 2 variants fall in new ranges, both OncoV1Manual: MAP2K1 V60M (2 → 4) and NF1 N1451I (1 → 3). Both stay VUS, so no classification changes.
  - **Follow-up:** when the builder is re-run, it must re-apply the extracted-ranges file and re-verify each row against the then-current ClinGen text, flagging any gene whose text has changed. Read each ClinGen specification, including tables such as VHL's hotspot table. Extract only explicitly stated ranges, store the verbatim source text with each row, and have a script check that every extracted number appears in that text. ClinGen remains the authority, and the check catches transcription errors, so per-row human review is not required. Expected gain is modest: some specs (e.g. BRCA1) state no ranges.
- **C. A non-ClinGen domain source: deferred to v3 (2026-12-03).** Candidate sources exist: UniProt (CC BY 4.0) domain, active-site, and binding-site features, and InterPro/Pfam domains. The open question is policy. Whole domains would cover FLT3 D835 and EZH2 Y646 but risk giving OM1 to most missense variants in kinase or enzyme domains. Active and binding sites alone match Horak's example ("active site of an enzyme") but are likely too narrow to help. FLT3/EZH2 undercalls are already addressed by 5.7 and 5.8. Original note: Fully automatic and would cover FLT3/EZH2. But Horak's OM1 is "critical and well-established part of a functional domain (e.g. active site of an enzyme)", and whole-domain annotations are broader. This is a policy decision with overcalling risk.

Concrete gap: the table has no rows for **FLT3** or **EZH2**, so OM1 is `not_available` for them. The Horak reference gives OM1 to most of the EZH2 (SET domain) and FLT3 (kinase domain) variants it evaluates. OM1 alone does not rescue these undercalls:

- for hotspot variants it replaces OM3 (net 0)
- other EZH2 variants go from 2 to 4, still VUS

It contributes alongside 5.2 and 5.7.

### 5.4 Non-coding hotspots (TERT promoter)

The Cancer Hotspots workbook is protein-level, so the recurrent TERT promoter variants (C228T / C250T) can never match. Horak includes TERT promoter variants (reference Likely Oncogenic, predicted VUS). Candidate change: a small non-coding hotspot table, matched on genomic coordinates.

**Status (2026-12-03): table built, not yet used by the code.**

- **File:** [data/noncoding_hotspots.csv](../data/noncoding_hotspots.csv), 5 rows: TERT promoter changes seen in ≥ 10 samples.
- **Supplies OM3/OS3 only, never OP3**, consistent with the hotspot supplement (5.7). OP3 implies a statistically defined hotspot. The first build had 47 rows, including 42 rare changes (1–9 samples) that would have earned OP3. They were removed on 2026-12-03. None were evaluation variants.
- **Source:** MSK-IMPACT 2017 (Zehir et al., *Nat Med* 2017), retrieved from the cBioPortal public API (study `msk_impact_2017`), snapshot date 2026-12-03. Counts are per tumor sample (~10,000 samples).
- **Columns:** gene, region, GRCh38 and GRCh37 positions, ref/alt, transcript HGVS (`NM_198253.3`), common name, position total, same-change count, the criterion the row gets at current thresholds, source, and snapshot date.
- **Same shape as Cancer Hotspots** (position totals plus per-change counts), so the existing OS3/OM3 thresholds apply unchanged:

  | Variant | GRCh38 | Position total | Same change | Criterion |
  | --- | --- | ---: | ---: | --- |
  | C228T (`c.-124C>T`) | chr5:1295113 G>A | 995 | 965 | OS3 |
  | C250T (`c.-146C>T`) | chr5:1295135 G>A | 285 | 284 | OS3 |
  | `c.-125_-124delinsTT` | chr5:1295113 GG>AA | 995 | 15 | OS3 |
  | C228A (`c.-124C>A`) | chr5:1295113 G>T | 995 | 13 | OS3 |
  | `c.-139_-138delinsTT` | chr5:1295127 GG>AA | 21 | 16 | OM3 |

- The GRCh38 coordinates match the evaluation inputs (C228T = `NC_000005.10:g.1295113G>A`, C250T = `NC_000005.10:g.1295135G>A`).
- **Extension of Horak:** Horak's OS3 refers to cancerhotspots.org. Using MSK-IMPACT counts for non-coding sites is our extension.
- **Expected effect:** C228T and C250T go from 1 to 5 (OS3 + OP4), still VUS; the Horak reference reaches Likely Oncogenic only with OS2, and functional curation is out of scope (5.6). C228A also gets OS3 and stays VUS, consistent with its Horak reference.
- **To implement:** in the hotspot lane, match exact genomic position and alleles against this table independently of VEP's consequence term, and record the source and snapshot date in `matchedData`. The table is a static snapshot (not part of the monthly refresh) unless a refresh script is added later.

### 5.5 Annotation failures

20 of 316 ClinVar rows fail annotation, so no prediction is made: TP53 7, PTEN 6, PIK3CA 3, BRAF 2, RB1 1, TERT 1. This is availability, not scoring, but those cases are lost entirely.

**Diagnosis (2026-12-03): transient VEP failures.**

- Re-running annotation for all 20 variants now succeeds (20 of 20 complete). The variants themselves are fine.
- The failures cluster by gene, and the evaluation list is sorted by gene. That pattern fits bursts of Ensembl REST rate limiting (429 with `Retry-After`) or timeouts on a heavy request (CADD + `dbNSFP=ALL`, 30 s timeout) during the batch run.
- Root cause in code: `fetch_vep_annotation_record` ([variant_annotator.py](../app/services/annotation/variant_annotator.py)) has **no retry**. Any timeout, network error, 429, or 5xx is skipped; if both query forms fail, annotation fails. By contrast, the ClinVar calls in `predictive.py` already retry with backoff and pacing.
- The saved evidence summaries record only `dataAbsentReason = error`, not the cause, which made this hard to diagnose after the fact.

**Fix: adopted for v2 (2026-12-03).** Non-scoring.

1. **Retry VEP calls** on timeouts, network errors, 429, and 5xx, with backoff and honoring `Retry-After`. Reuse the existing ClinVar retry pattern (`_get_retry_delay_seconds`, configurable retry count and delay via environment variables).
2. **Optional pacing** of VEP requests during batch and evaluation runs, as already done for NCBI.
3. **Record the failure cause** (HTTP status or timeout, per query form) in `annotationError`. Surface it in the evidence summary, so future failures can be diagnosed from the outputs.
4. **Tests:** stub VEP responses to cover retry-then-succeed, retry exhaustion, and `Retry-After` handling, with retry delays set to zero in tests.

This matters more in v2, because `SpliceAI=1` (section 2) makes each VEP request somewhat heavier.

**Implemented (2026-12-04).** `VEP_MAX_RETRIES` (default 3), `VEP_RETRY_DELAY_SECONDS` (default 1.0, linear backoff unless `Retry-After` is given), `VEP_MIN_REQUEST_INTERVAL_SECONDS` (default 0, pacing off). Non-retryable statuses (e.g. 400) move straight to the next query form, as before. `annotationError.failures` records, per query form, the cause (e.g. `HTTP 429 after 4 attempts`, `HTTP 400 (Unable to parse HGVS notation)`, `timeout (ReadTimeout) after 4 attempts`), HTTP status, and attempts; the causes are also in `annotationError.message`. `/summarizeEvidence` has a new top-level `annotationError` field (null unless annotation failed). The FHIR Observation is unchanged. The ClinVar retry code was left as is.

### 5.6 AI-assisted offline curation (optional)

Calling an AI agent at prediction time for literature lookup is **not** proposed:

- cost per request
- non-reproducible results
- hard to audit
- risk of fabricated citations

A deterministic alternative is to use an agent **offline as a curation assistant**:

1. The agent proposes candidate rows for the curated tables (functional evidence, OM1 domains, gene roles, OP2 rules), with citations.
2. A person reviews them.
3. Approved rows become ordinary lookup data.

The cost is one-time per gene or variant rather than per request, and the algorithm stays deterministic and reproducible. This would mainly help scale items 5.1–5.3.

**Status: deferred to v3 (2026-12-03).** The most valuable use identified is a literature-curated functional table, with PMID and verbatim quote per row, to resolve functional discrepancies and fill ClinMAVE gaps (e.g. EZH2, FLT3). Every row needs human review, and there is no review capacity for v2. If revisited:

- choose genes or variants by a rule independent of the evaluation sets, to avoid circularity
- define written classification rules first
- start with a small pilot to gauge review time and accuracy

### 5.7 Hotspot source coverage for hematologic malignancies

The hotspot lane only ever scores too low in Horak (19 downward, 0 upward). A key cause is that the Cancer Hotspots workbook (`data/hotspots_v2.xlsx`) was built mainly from solid tumors, so hotspots in blood cancers have counts too low to reach Horak's thresholds:

- OS3: ≥ 50 samples at the residue and ≥ 10 with the same change
- OM3: ≥ 10 with the same change

| Variant | Residue total in workbook | Same change | v1 call | Horak reference |
| --- | ---: | ---: | --- | --- |
| FLT3 D835Y | 17 | 11 | OM3 (+2) | OS3 (+4) |
| FLT3 D835H | 17 | 2 | OP3 (+1) | OS3 |
| FLT3 D835V | 17 | 1 | OP3 | OS3 |
| FLT3 D835E | 17 | 3 | OP3 | OM3 |
| EZH2 Y646F | 38 | 13 | OM3 (suppressed by OM4) | OS3 |
| FLT3 N676K and several EZH2 variants | not in workbook | — | 0 | some OM3 |

FLT3 D835 (AML) and EZH2 Y646 (lymphoma) are among the best-established hotspots in their diseases. The shortfall is in the data source, not the scoring code or thresholds.

- Example effect: FLT3 D835Y scores 4 today (OM3 + OP1 + OP4). With OS3 it would score 6, i.e. Likely Oncogenic.
- Candidate change: supplement Cancer Hotspots with a hotspot source that includes hematologic malignancies, combined per residue and per protein change before the existing OS3/OM3/OP3 thresholds are applied. The thresholds themselves stay unchanged.
- Related: the predictive lane's ClinVar-based OS1/OM4 also did not fire for the FLT3 D835 variants, reflecting sparse somatic oncogenicity classifications in ClinVar.

**Sources considered (2026-12-03):**

| Source | Notes |
| --- | --- |
| Cancer Hotspots v2 (current) | ~25k tumors, mostly solid; dated (2017) |
| 3D Hotspots (Gao et al. 2017) | same era and tumors |
| **cBioPortal public studies** | counts per residue and change via the public API; refreshable; includes hematologic cohorts. **Chosen** |
| AACR Project GENIE | ~200k tumors incl. hematologic; requires registration and data-use terms via Synapse |
| COSMIC | largest curated counts; usage restrictions |

**Design: adopted (2026-12-03).**

1. **Supplement, don't replace.** For each residue and protein change, use the highest count across Cancer Hotspots and the supplement (not the sum). Then apply Horak's existing OS3/OM3/OP3 thresholds unchanged.
   - **The supplement only supplies OM3 and OS3** (≥ 10 patients with the same change), never OP3. OP3 means the residue is a statistically defined hotspot in cancerhotspots.org. The supplement has no significance test, so a change seen in one patient must not earn OP3.
2. **Cohort rule, fixed before building:** the largest public pan-cancer cohort, plus the largest public cohort for each major hematologic type (AML, MDS, CLL, DLBCL), by sample count in cBioPortal's study list. Changing the cohort list is a deliberate decision, recorded in the changelog.
3. **Deduplication:** each patient counts once per residue and change across all chosen cohorts. MSK cohorts share patient IDs (`P-…`); other cohorts are keyed by study and patient.
4. **Scope:**
   - genes with an OncoKB oncogene/TSG/both role
   - single-residue protein changes (missense and nonsense) only; indels stay with Cancer Hotspots
   - only changes seen in ≥ 10 patients are kept, since only those can reach OM3/OS3
5. **Build:** a script pulls mutations from cBioPortal's public API for the chosen cohorts and writes a table with per-residue and per-change patient counts, cohort list, and snapshot date. It is plain downloading and counting, so it can join the monthly refresh. The cohort list only changes by decision.
6. **Provenance:** `matchedData` records which source supplied the count (Cancer Hotspots or supplement) and the snapshot date.
7. **Caveat:** cBioPortal protein changes use each study's canonical transcript, which may differ from MANE for some genes. This is the same gene-level matching limitation the current hotspot lane already has.

**Preview (before the cohort rule was fixed; four hand-picked cohorts):** FLT3 D835 residue total 66 (D835Y 28, D835H 18, D835V 12) and EZH2 Y646 residue total 155 (Y646F 60), all reaching OS3. That would rescue D835H, D835V, and EZH2 Y646F (D835Y is already rescued via 5.8). The rule-based table supersedes this preview.

**Built (2026-12-03), not yet used by the code:** [data/hotspots_supplement.csv](../data/hotspots_supplement.csv), with provenance in [data/hotspots_supplement.csv.manifest.json](../data/hotspots_supplement.csv.manifest.json).

- **Cohorts selected by the rule:**
  - pan-cancer: `msk_impact_50k_2026` (54,331 samples)
  - AML: `aml_target_gdc` (2,766)
  - MDS: `mds_mskcc_2020` (4,231; includes many AML/MDS patients)
  - CLL: `cll_broad_2022` (1,154)
  - DLBCL: `dlbcl_duke_2017` (1,001)
- **Table:** 1,673 rows (gene, residue, protein change, residue patients, change patients), about 40 KB. Patients are deduplicated across cohorts. At current thresholds, 620 rows reach OS3 and 1,053 reach OM3.
  - The first build kept every observed change (~210,000 rows, 36 MB) and would have let single observations earn OP3. It was filtered to ≥ 10 patients, and the supplement no longer supplies OP3.
- **Key counts:**
  - FLT3 D835 residue total 193 (D835Y 97, H 41, V 33, E 30 → all OS3); mostly from `mds_mskcc_2020`
  - EZH2 Y646 residue total 79 (Y646N 40, F 28 → OS3)
- **Simulated effect on the evaluation sets** (highest count of Cancer Hotspots and supplement; existing interaction rules applied):

  | Effect | Count | Variants |
  | --- | ---: | --- |
  | Rescues (undercall → Likely Oncogenic) | 8 | Horak: FLT3 D835H/V/E/Y (D835Y also via 5.8), EZH2 Y646F, TP53 E180K; ClinVar: TP53 E326*; OncoV1Manual: PIK3CA R93Q |
  | New overcall | 1 variant (in 2 sets) | PIK3CA H1047Q (reference VUS) |
  | New undercalls | 2 | KRAS G12F, TP53 R181C (Likely Oncogenic → VUS) |
  | Moves within the oncogenic family | 9 | between Likely Oncogenic and Oncogenic |

  The new undercalls follow from Horak's interaction rules: OS3 suppresses OM1 and OM4. Upgrading OP3 (+1) to OS3 (+4) while losing OM1 and OM4 (+4) nets −1.
- **Net:** clearly positive, about 7 rescues beyond 5.8.
- **To implement:**
  - move the build script into the repo (it is currently a scratch script) and add it to the monthly refresh. **Moved (2026-12-04):** `app/services/utilities/hotspot_supplement_builder.py`; its rebuild on 2026-12-04 reproduced the table exactly. Monthly refresh is step 5
  - use the highest count of the two sources in the hotspot lane, recording the source in `matchedData`

### 5.8 Predictive lane: CIViC oncogenicity assertions as a second OS1/OM4 source

**Status: adopted (2026-12-03).**

OS1 and OM4 depend on a "previously established oncogenic" variant:

- **OS1 (+4):** same amino-acid change
- **OM4 (+2):** different missense change at the same residue

Today only ClinVar somatic oncogenicity classifications establish this. In v2, a CIViC oncogenicity assertion (accepted or submitted) also does.

- **What an assertion is:** a complete Horak-SOP classification of one variant by CIViC curators, with codes, score, final call, and supporting evidence items. Example: [AID230](https://civicdb.org/assertions/230), EZH2 A682G, Likely Oncogenic (score 8; OS2, OM1, OP3, OP4) in follicular lymphoma.
- **Which assertions count:** status **Accepted or Submitted** (decided 2026-12-03; Submitted assertions have not yet completed CIViC editor review), type Oncogenic, direction Supports, significance **Oncogenic or Likely Oncogenic**. This matches the ClinVar path, which accepts "oncogenic", "likely oncogenic", and "oncogenic/likely oncogenic" (`_is_supported_somatic_oncogenicity` in `predictive.py`).
- **Disease:** assertions are disease-specific, but OS1/OM4 (and the ClinVar path) are not tumor-type dependent. An assertion therefore establishes oncogenicity regardless of disease. The assertion's disease is recorded in `matchedData`.
- **Matching:** on gene and protein change (OS1) or residue (OM4), consistent with the ClinVar path. CIViC variants also carry ClinGen Allele Registry IDs, which our normalizer obtains (`identifiers.caid`), for exact matches.
- **Provenance:** CIViC data is CC0, released monthly. Pin a release (snapshot date, per section 4). `matchedData` records which source established the variant (ClinVar, CIViC, or both), the assertion ID, and its CIViC status (Accepted or Submitted).
- **Coverage (2026-12-03):** 59 accepted and 64 submitted oncogenicity assertions, including fusions, benign, and VUS. Oncogenic or Likely Oncogenic, excluding fusions: 26 accepted plus 28 submitted, about 54 variants, including several EZH2 and FLT3 variants. The yield is small, but so is the cost.
- **Evaluation:** CIViC curators apply the same SOP, and some assertions may overlap with the curation behind our reference sets. AID230 closely matches the Horak reference for the same variant. The evaluation (section 8) flags reference variants with a CIViC assertion and reports metrics with and without them, as for ClinVar-informed variants.
- **Not adopted:** CIViC *functional evidence items* for the functional lane (see 5.2).

**Data access design.** This uses a local snapshot, not live calls, the same pattern as ClinMAVE and the hotspot workbook.

1. **Snapshot script**, run occasionally, like `clinmave_downloader.py`:
   - CIViC's nightly download (`nightly-AssertionSummaries.tsv`) has no status column and contains only Accepted assertions (57 oncogenic rows vs 59 accepted in the API, 2026-12-03). It cannot supply Submitted assertions.
   - The script therefore queries CIViC's public GraphQL API (`https://civicdb.org/api/graphql`, no key needed) for oncogenicity assertions with status Accepted or Submitted.
   - For each assertion it saves the ID, status, significance, disease, and the variant: gene, protein change (e.g. `A682G`), and ClinGen Allele Registry ID.
   - Output: a small file such as `data/civic/oncogenicity_assertions.tsv` (~123 rows), plus a manifest with the snapshot date.
   - **Done (2026-12-04):** `app/services/utilities/civic_assertions_downloader.py` wrote `data/civic/oncogenicity_assertions.tsv` (123 Accepted/Submitted assertions, all significances, one row per assertion variant) and its manifest. 54 are Oncogenic/Likely Oncogenic single gene variants (46 with a ClinGen Allele Registry ID), as estimated above.
2. **At prediction time, no network calls:**
   - The predictive lane loads the file once and builds in-memory lookups: by ClinGen Allele Registry ID (exact match), by gene + protein change (OS1), and by gene + residue (OM4). Each check is a dictionary lookup.
   - Only Oncogenic / Likely Oncogenic, single-variant assertions are indexed. Fusions, splice-site profiles, and multi-variant molecular profiles are skipped.
3. **Combining with ClinVar:** OS1 or OM4 fires if either source establishes oncogenicity. `matchedData` records the source, assertion ID, status, and disease.

Why not query CIViC live, as ClinVar is queried today:

- it would add network delay and a point of failure to every request
- results could change between runs, breaking the pinned-snapshot and reproducibility policy (section 4)
- the dataset is tiny, so a local copy costs nothing

Note: the ClinVar lookup for OS1/OM4 remains a live E-utilities call and is the exception to the snapshot policy. Moving it to a snapshot is a possible later change, not part of this item.

## 6. Thresholds Policy

**Decision (2026-12-01):** any new threshold in v2 is set before the evaluations are run, from published guidance or by equivalence with existing rules. It is **not** adjusted after seeing evaluation results. We have no independent source of truth to tune against, and tuning on the evaluation sets would make the evaluation circular.

| Rule | Threshold | Rationale |
| --- | --- | --- |
| SBP2 splicing check | SpliceAI max delta score ≤ 0.10 | Published ClinGen SVI cut-off for "no splicing impact" (Walker et al. 2023) |
| OP1 splicing line | SpliceAI max delta score ≥ 0.20 | Published ClinGen SVI cut-off supporting a splicing effect (Walker et al. 2023) |
| Hotspot supplement (5.7) | Existing Horak thresholds: OS3 = ≥ 50 patients at the residue and ≥ 10 with the same change; OM3 = ≥ 10 with the same change. Supplies OM3/OS3 only, never OP3. Uses the highest count of Cancer Hotspots and the supplement | Horak thresholds unchanged. OP3 implies a statistically defined hotspot, which the supplement cannot establish |
| Hotspot supplement cohorts (5.7) | Largest public pan-cancer cohort, plus the largest public cohort for each of AML, MDS, CLL, DLBCL | Rule fixed before the table was built |
| TERT non-coding table (5.4) | Same as the hotspot supplement: OM3/OS3 only, ≥ 10 samples with the same change | Consistency with 5.7 |
| CIViC assertions (5.8) | Status Accepted or Submitted; significance Oncogenic or Likely Oncogenic | Matches the ClinVar path's accepted classifications |
| OncoKB gene roles (5.1) | `ONCOGENE` → oncogene, `TSG` → TSG, `ONCOGENE_AND_TSG` → both; anything else → no role | Direct mapping of OncoKB's `Gene Type` |
| ClinMAVE panel (5.2) | ClinMAVE genes with an OncoKB oncogene/TSG/both role | Rule independent of the evaluation sets |
| Dual-role genes and OVS1 (5.1) | A null variant in a "both" gene gets OVS1 via its TSG role | Policy decision |

Existing v1 thresholds that v2 keeps unchanged include CADD ≥ 15 (OP1), phyloP < 2.0 (SBP2), and the population and classification cut-offs.

Any further section 5 item adopted that introduces a threshold or selection rule is added here, with its rationale, before evaluation.

## 7. Plan

Do the non-scoring changes (step 3) before the scoring changes (step 4), especially the VEP retry. That way the v2 evaluation is not disturbed by transient annotation failures, and classification changes come only from scoring changes.

1. **Tag `v1.0.0` on commit `7d1a015`** before committing any v2 changes. The 2026-12-03 data refreshes are still uncommitted.
2. **Data and provenance: done (2026-12-04).**
   - built during design (2026-12-03): ClinMAVE panel (5.2), OM1 table rebuilt on OncoKB genes (5.3), TERT non-coding table (5.4), hotspot supplement (5.7)
   - OncoKB Cancer Gene List in `data/OncoKB_CancerGeneList.tsv`, with a manifest: source URL, download date, data version, checksum (5.1)
   - ClinMAVE stored as `.csv.gz`, `data/clinmave/SOURCE.md` added, `genes.txt` dropped; the downloader's gene-exists check was done here too (section 4 data size, 5.2)
   - hotspot-supplement build script moved into the repo (5.7)
   - CIViC oncogenicity-assertion snapshot script and file (5.8)
   - OM1 builder uses the OncoKB roles instead of `genes.txt` and re-applies the extracted ranges (5.3)
   - machine-readable manifests for each source (section 4)
3. **Non-scoring changes: done (2026-12-04).**
   - VEP retry with backoff and `Retry-After`; record the failure cause in `annotationError` and the evidence summary (5.5). **Done (2026-12-04)**
   - echo `tumorType` in `/summarizeEvidence` and as a FHIR extension (section 3). **Done (2026-12-04)**
   - single version constant used by FastAPI, `Observation.method`, `algorithmVersion`, `/` and `/health` (section 4). **Done (2026-12-04):** `ALGORITHM_VERSION` in `app/version.py`, set to `2.0.0-dev` during development so no interim output is labelled as the release; evaluation output metadata is added with the evaluation output-directory option (step 7)
   - curated-data snapshot dates in `matchedData` and `/health` (section 4). **Done (2026-12-04):** `matchedData.dataSnapshots` per lane, `dataSnapshots` in `/health`. Manifests were added for the Cancer Hotspots workbook, `op2_rules.csv`, and `_Dict_Gene.csv`, whose original download dates were never recorded, so their snapshot date is the date they entered the repository (stated in each manifest). Sources added in step 4 join this list as they are wired in. The optional staleness flag was not implemented
   - ~~ClinMAVE downloader: check that a gene exists before exporting; stop writing `genes.txt` (5.2)~~ done in step 2
4. **Scoring changes: done (2026-12-04).**
   - SpliceAI: add `SpliceAI=1` to VEP, the SBP2 check (≤ 0.10), and the OP1 splicing line (≥ 0.20) (section 2). **Done (2026-12-04)**
   - gene roles from OncoKB, replacing the dictionary roles; dual-role OVS1 policy (5.1). **Done (2026-12-04)**
   - functional lane: protein-level matching fallback, reading compressed ClinMAVE files (5.2). **Done (2026-12-04);** compressed reading was done in step 2. ClinMAVE rows whose `Identifier` is a multi-nucleotide change with a plain missense protein outcome (e.g. `c.…delins… (p.Arg175His)`) are included in the protein index, since the fallback matches on the amino-acid change
   - hotspot lane: use the higher count of Cancer Hotspots and the supplement (OM3/OS3 only), plus the TERT non-coding table matched on genomic position (5.4, 5.7). **Done (2026-12-04):** residue and change counts each take the higher source; the supplement contributes only when it has the exact change, so it never yields OP3. The TERT table is matched on the normalized GRCh38 genomic HGVS, ahead of the gene-symbol check (promoter variants normalize without a gene symbol). Live check: FLT3 D835H → OS3, Likely Oncogenic; all five TERT rows match (including GRCh37 input) and stay VUS
   - predictive lane: CIViC assertions as a second OS1/OM4 source (5.8). **Done (2026-12-04):** OS1 matches by ClinGen Allele Registry ID or gene + protein change, and applies only to variants with a protein change (as for ClinVar); a CIViC match applies even if the ClinVar lookup fails. Live: FLT3 D835Y → OS1 (CIViC AID216), Likely Oncogenic
5. **Refresh automation:** the single refresh command and the monthly GitHub Actions job that opens a pull request when data changes (section 4). **Done (2026-12-04):** `python -m app.services.utilities.refresh_data` (OncoKB, ClinMAVE, CIViC, hotspot supplement; continues past a failing source and reports it) and `.github/workflows/data-refresh.yml` (1st of each month, 06:00 UTC, plus manual runs). The pull request description lists changed sources, a draft changelog entry, failures, and reminders for the sources not refreshed automatically. Bob must enable "Allow GitHub Actions to create and approve pull requests" in the repository settings; scheduled runs start once the workflow is on the default branch (after v2 is merged)
6. **Tests** for each change. For external calls (VEP retry, cBioPortal, CIViC), use stubbed responses.
7. **Evaluate** on v2 and compare against the existing v1 outputs (section 8). **Done (2026-12-04);** results in section 8. Review every variant whose classification changed. Thresholds are **not** adjusted after seeing results (section 6).
8. **Update all relevant documentation** to describe v2 (**done 2026-12-04**, updated alongside each change, with a final consistency pass):
   - `README.md`: current scope, endpoint and response descriptions (`tumorType` echo, `algorithmVersion`), SBP2 and OP1 splicing behaviour, and the adopted section 5 changes
   - `docs/evidence-and-scoring.md`: all rule changes, thresholds with their rationale (section 6), and prediction rendering (`tumorType` extension)
   - `docs/architecture-notes.md`: VEP `SpliceAI=1` and retry, new data sources and annotation fields, version plumbing, snapshot dates
   - `docs/evaluation.md`: per-version output locations and the v1/v2 comparison
   - data manifests and `SOURCE.md` files for each curated source
   - Swagger/OpenAPI text in `app/api/routes.py`
   - this design doc: set status to "Implemented in v2.0.0" and note any deviations
9. **Release:** set `ALGORITHM_VERSION` to `2.0.0`, `CHANGELOG.md` v2.0.0 entry, GitHub Releases for the `v1.0.0` and `v2.0.0` tags (decided 2026-12-04: both created at this step), then deploy to Render (section 4).
10. **MTB app follow-ups** (section 12):
    - use the same OncoKB gene list version
    - read the predictor version from `Observation.method.coding[0].version`, not from the method text
    - update MTB documentation and UI text that mentions the predictor version (e.g. the oncogenicity predictor dialog box stating "v1"), ideally displaying the version from the response
    - revisit how predictions are stored and purged in the FHIR server

### Deviations from the design during implementation (2026-12-04)

- **OncoKB list is downloaded automatically** from OncoKB's public API (no key), so it is part of the monthly refresh rather than a manual step. The download (data version v7.8) adds roles for FOXO4 and FSTL3 compared with the MTB app's copy, so the ClinMAVE panel is 202 genes, not 201.
- **Manifests are JSON** (`<file>.manifest.json`; ClinMAVE: `download-manifest.csv` plus a generated `SOURCE.md`), and writers only rewrite changed data.
- **Sanity gate** added to every downloader (section 4, item 2a), decided during implementation.
- **Version constant was `2.0.0-dev`** during development, so the v2 evaluation outputs carry that label; set to `2.0.0` at release with no other code change since the evaluation run.
- **`/summarizeEvidence` gains `annotationError`** (VEP failure causes), in addition to `tumorType` and `algorithmVersion`.
- **Dual-role OVS1** does not apply when the supplied tumor type maps the gene to oncogene (5.1 clarification).
- **ClinVar OS1/OM4 match on the record's title protein change**, and OM4 requires a missense candidate (pre-existing bug found in evaluation).
- **CADD is taken from the VEP CADD plugin only** (`CADD=1`), never from dbNSFP's same-named fields (pre-existing bug found in evaluation).
- **Evaluation tooling:** `runEvaluation.py` options and metadata, and `evaluation/compareVersions.py` for attributed v1/v2 comparison.
- **`data/_Dict_Gene.csv` removed** (decided by Bob, 2026-12-04): no longer read by the code since roles come from OncoKB; available at the `v1.0.0` tag.

## 8. Evaluation Plan

- **Outputs:** run `evaluation/runEvaluation.py` on v2. Write the outputs alongside, not over, the existing v1 outputs (e.g. `evaluation/output/v2/`), so the comparison stays on disk. The script currently overwrites fixed output files, so it needs an output-folder option. **Done (2026-12-04):** `--output-dir`, `--label`, `--reference-set`, `--source`, plus an `evaluation-metadata` JSON per run (algorithm version, date, data snapshots); commands in `docs/evaluation.md`.
- **Baseline:** compare against the existing v1 evaluation outputs. v1 is not rerun: the commits since those outputs were produced did not change scoring.
- **Report:**
  - category and score metrics per reference set (existing)
  - swimlane deltas for the lanes touched by v2
  - every variant whose classification changed, with the inputs that drove the change, **attributed to the v2 change responsible** (OncoKB roles, dual-role policy, hotspot supplement, TERT table, CIViC, SpliceAI, protein-level matching), using evidence codes and `matchedData` sources
  - metrics with and without reference variants that have a CIViC oncogenicity assertion (5.8), to expose any circularity
- **Like-for-like comparison:** the VEP retry (5.5) should make the 20 ClinVar rows unavailable in v1 evaluable in v2, which changes the denominators. Report metrics on the full v2 set **and** on the rows evaluable in both versions.

**Expected results, recorded before implementation (2026-12-03).** These come from simulations on the v1 outputs:

| Change | Expected effect on the 78 v1 undercalls (oncogenic reference, predicted VUS/benign) |
| --- | --- |
| OncoKB gene roles (5.1) | ~14 rescues, nearly all OncoV1Manual; ~1 new overcall (MAGI2). Replacing *all* roles may shift other results in either direction, which was not simulated |
| Dual-role OVS1 policy (5.1) | 1 rescue (BARD1); overlaps with OncoKB roles |
| Hotspot supplement (5.7) | 8 rescues (~7 beyond CIViC); 1 new overcall (PIK3CA H1047Q, in two sets); 2 new undercalls (KRAS G12F, TP53 R181C); 9 moves within the oncogenic family |
| CIViC assertions (5.8) | 4 rescues in Horak (BRAF D594N, BRAF V600K, EZH2 A682G, FLT3 D835Y) |
| SpliceAI SBP2 check and OP1 line (section 2) | ~0 |
| ClinMAVE panel and protein-level matching (5.2) | 0 on current undercalls |
| TERT non-coding table (5.4) | 0 classification changes (C228T/C250T reach 5, still VUS) |
| OM1 extracted ranges (5.3 option B) | 0 classification changes (MAP2K1 V60M 2 → 4, NF1 N1451I 1 → 3, both still VUS) |
| **Total** | **~25 of 78 rescued (~32%)** |

If the real v2 results differ markedly from these expectations, treat it as a likely implementation bug to investigate, not a result to accept.

**Results (2026-12-04, after the fixes below):** see [evaluation-review-v2.md](../evaluation/output/v2/evaluation-review-v2.md) and [comparison-v1-v2.md](../evaluation/output/v2/comparison-v1-v2.md).

| Reference set | Category agreement (v1 → v2) | Oncogenic undercalls (v1 → v2) | Unavailable (v1 → v2) |
| --- | --- | --- | --- |
| Horak | 71.3% → 78.7% | 24 → 14 | 0 → 0 |
| OncoV1Manual | 71.9% → 80.7% | 29 → 14 | 0 → 0 |
| ClinVar | 88.2% → 88.0% (like-for-like 87.5%) | 25 → 19 | 20 → 0 |

31 of the 78 v1 undercalls were rescued (expected ~25), with 1 new undercall (KRAS delins; predicted interaction effect) and 12 new overcalls, all attributed (most predicted, accepted as designed, or caused by the ClinVar reference snapshot being older than current ClinVar). Every changed variant is attributed to a cause.

**Findings from the first v2 run (Horak, 2026-12-04) and decisions:**

- **ClinVar OS1/OM4 matched isoform aliases (pre-existing v1 bug; fixed 2026-12-04, decided by Bob).** ClinVar's `protein_change` field lists aliases from every isoform, so TP53 E339* (nonsense) carries the alias "E180*" from a shorter isoform, and OM4 fired for TP53 E180K. ClinVar records are now compared on the protein change in their title (preferred transcript, normally MANE Select), and OM4 requires a missense candidate, matching Horak's "different missense change at the same residue".
- **Reference-list typo fixed (decided by Bob).** `variantListMaster.csv` had `NM_004333.6: c.1406G>A` (stray space), which ClinGen rejects; the v1 Horak list did not have the space.
- **EZH2 dual-role outcome accepted as designed (decided by Bob).** OncoKB lists EZH2 as ONCOGENE_AND_TSG (the old dictionary: oncogene), so a splice-acceptor variant now receives OVS1 (Oncogenic, 10) where Horak has VUS. EZH2 acts as a tumor suppressor in myeloid neoplasms; this is an expected consequence of adopting OncoKB roles and the dual-role policy.
- **Expected-results correction: CIViC.** BRAF D594N and V600K receive OS1 from CIViC, but both already had OS3 (hotspot), which OS1 suppresses, so their scores do not change. The pre-implementation simulation counted them as rescues; the CIViC estimate is 2 rescues in Horak, not 4.
- **CADD came from dbNSFP, not the CADD plugin (pre-existing v1 bug; fixed 2026-12-04, at Bob's direction to decouple CADD from dbNSFP).** The VEP request sent `CADD=true`, which does not enable Ensembl's CADD plugin (`CADD=1` does), so `cadd_phred`/`cadd_raw` came from dbNSFP's copy of CADD, which in Ensembl 116 is wrong for many variants (always too low when wrong: KRAS Q61K 2.8 vs official CADD v1.7 35). Of 35 ClinVar-set variants whose CADD changed between the v1 and v2 runs, the v1 run matched official CADD for 17 and the first v2 run for 16. The request now uses `CADD=1`, CADD is accepted only from plugin output (numeric raw score), with a dedicated CADD-only request as fallback, and the source is recorded. Verified live: 36/36 variants match official CADD v1.7. This explains most OP1 flips in the first v2 run; the evaluation is rerun after the fix.
- **External data drift:** TP53 E180K's CADD changed from 1.1 (v1 run) to 26.8 (same code), an upstream Ensembl/CADD update, and ClinVar classifications have changed since the v1 run. Some differences between the runs are therefore not caused by v2.

**Interpretation caveats:**

- **ClinVar circularity:** ClinVar labels may derive partly from computational predictors, and ClinVar also feeds our predictive lane.
- **OncoV1Manual tends to overcall,** so gains there (mostly from OncoKB roles) may partly reflect agreement with reference overcalls.
- **CIViC circularity:** some CIViC assertions may share curation with our reference sets (5.8).

## 9. Decisions Recorded

Ordered by section.

| Section | Topic | Decision |
| --- | --- | --- |
| 2 | SBP2 splicing check | SpliceAI via VEP, max delta score ≤ 0.10 (2026-12-02) |
| 2 | SpliceAI unavailable for a synonymous variant | Fall back to today's SBP2 behaviour; record that the splicing check was absent |
| 2 | OP1 splicing line | OP1 if CADD ≥ 15 or SpliceAI max delta score ≥ 0.20 (2026-12-02) |
| 2 | OVS1 for predicted (non-canonical) splice disruption | **Not adopted** (2026-12-02). Predictions do not drive OVS1 |
| 3 | `tumorType` in responses | **Adopted** option A: echo in `/summarizeEvidence` and as a FHIR extension. Coded representation (option B) deferred to the terminology design doc |
| 3 | `tumorType` vocabulary | Keep the current strict list for v2. Hierarchical terminology (e.g. OncoTree, SNOMED CT) deferred to a separate future design doc |
| 4 | Versioning | Semantic versioning keyed to scoring behaviour. Scoring code change = major; output additions and curated-data refreshes = minor |
| 4 | v1 baseline | Existing evaluation outputs; tag `v1.0.0` on commit `7d1a015` before committing v2 changes; no rerun |
| 4 | Running v1 and v2 side by side | No; v2 replaces v1, with no feature flag |
| 4 | Changelog | `CHANGELOG.md` as source of truth, plus a GitHub Release per version tag |
| 4 | Monthly data refresh | Plain downloads only, fully automated. Opens a pull request when data changes, which Bob reviews and merges. Sources needing further processing (e.g. the OM1 builder) are excluded |
| 4 | Data size | Store ClinMAVE per-gene CSVs gzip-compressed (~231 MB → ~13 MB). No Git LFS for now |
| 5.1 | Gene-role source | **OncoKB Cancer Gene List replaces the existing dictionary roles** (2026-12-03). OncoKB permission received, no conditions. Stored as `data/OncoKB_CancerGeneList.tsv` with a provenance manifest |
| 5.1 | Dual-role genes and OVS1 | **Adopted** (2026-12-02): a null variant in a dual-role gene gets OVS1 via its TSG role, without `tumorType` |
| 5.2 | ClinMAVE panel | **Adopted** (2026-12-03): all ClinMAVE genes with an OncoKB oncogene/TSG/both role (201 genes; 202 with OncoKB v7.8) |
| 5.2 | Functional lane: protein-level matching fallback | **Adopted** (2026-12-03): missense only, same MANE transcript, after exact match fails |
| 5.2 | `genes.txt` | **Dropped** (2026-12-03); the manifest and `SOURCE.md` record the panel |
| 5.2 | CIViC functional evidence items for the functional lane | **Not adopted** (2026-12-03): tiny coverage (181 items) and labels that don't fit our mapping |
| 5.2 | Require more than one functional study for OS2/SBS2? | **No (2026-12-03).** A ClinMAVE classification is treated as "well-established" (Horak's wording for both OS2 and SBS2). Requiring multiple datasets would rescue ~5 SBS2-driven TP53 undercalls but would also reduce OS2 calls. Single-dataset SBS2 conflicts are accepted as following the data |
| 5.3 | OM1 table | **Rebuilt** on all OncoKB oncogene/TSG/both genes (2026-12-03): 9 ready genes. The builder runs on demand, not in the monthly refresh. Option B done: explicitly stated ranges extracted and verified for 9 more genes (18 ready). Option C (non-ClinGen domain source) deferred to v3 |
| 5.4 | TERT non-coding hotspot table | **Adopted** (2026-12-03): 5 rows (≥ 10 samples, OM3/OS3 only) from MSK-IMPACT 2017 |
| 5.5 | Annotation failures | **Adopted** (2026-12-03): VEP retry with backoff and `Retry-After`; record the failure cause |
| 5.6 | AI-assisted offline curation | **Deferred to v3** (2026-12-03): no human review capacity for v2 |
| 5.7 | Hotspot supplement | **Adopted** (2026-12-03): cBioPortal cohorts selected by rule (largest pan-cancer plus largest AML, MDS, CLL, DLBCL); patients deduplicated; supplies OM3/OS3 only; higher count of Cancer Hotspots and the supplement |
| 5.8 | CIViC oncogenicity assertions for OS1/OM4 | **Adopted** (2026-12-03): Accepted or Submitted; Oncogenic or Likely Oncogenic; any disease; local snapshot via the CIViC API; evaluation flags overlapping variants |
| 6 | Threshold tuning after evaluation | Not done |
| — | Suppress OP1 when OVS1 applies? | **No (2026-12-01).** Horak defines no OP1/OVS1 interaction rule, so we follow Horak. Impact check on the v1 outputs: 53 of 108 OVS1 variants also get OP1. Suppressing OP1 would change 37 classifications, all downward (33 Oncogenic → Likely Oncogenic, 4 Likely Oncogenic → VUS), nearly all against oncogenic reference labels. That would worsen undercalling |

## 10. Open Items

| Item | Owner / status |
| --- | --- |
| ClinMAVE update cadence and citable versions (5.2) | **Closed.** Answered 2026-12-05 and 2026-12-21: maintenance continues, but no fixed release schedule and no citable version, so snapshot dates in `download-manifest.csv` remain the only version record. Correspondence in `functional-data-design.md` section 8 |
| Tag `v1.0.0` on commit `7d1a015` (the last commit before v2 data changes; the 2026-12-03 data refreshes are uncommitted) | Before committing any v2 changes |

## 11. Out of Scope

See section 9 for the rationale behind each decision.

**Out of scope for v2:**

- changing the score-to-classification thresholds
- changing the computational lane beyond the OP1 splicing line (CADD and FATHMM-XF rules stay as in v1)
- non-GRCh38 inputs beyond what the current normalization supports
- running v1 and v2 side by side, or feature flags (section 4)

**Deferred to v3 or later:**

- tumor-type terminology: hierarchical vocabulary, coded FHIR tumor type (section 3 option B), and per-cancer gene roles. This needs its own design document
- AI-assisted literature curation of functional data (5.6)
- a non-ClinGen domain source for OM1 (5.3 option C)
- moving the ClinVar OS1/OM4 lookup from a live call to a local snapshot (5.8)

**Considered and not adopted:**

- OVS1 driven by predicted (non-canonical) splice disruption (section 2)
- requiring more than one functional study for OS2/SBS2 (5.2)
- CIViC functional evidence items for the functional lane (5.2)
- suppressing OP1 when OVS1 applies

## 12. Implications for the MTB App

The MTB app is a client of the predictor. This section covers only what matters to a client: request changes, and the exact changes to the FHIR response. The full list of v2 changes, including their causes, belongs in the changelog (section 4).

### Request changes

None. Endpoints, parameters, and input formats (HGVS or SPDI; optional `tumorType`) are unchanged.

### FHIR response changes (`GET /predictOncogenicity`, `POST /predictOncogenicity`)

All changes are additive: no element is removed or renamed, and the Observation/Bundle structure is unchanged.

| Element | v1 | v2 |
| --- | --- | --- |
| `Observation.extension` | submitted-variant extension only | adds a `tumor-type` extension (`valueString`) when `tumorType` was supplied; absent otherwise (section 3) |
| `Observation.method.coding` | absent | **new:** one coding (`system` = the temp code system, `code` = `oncogenicity-predictor`) whose **`version`** carries the predictor version, e.g. `2.0.0` (section 4) |
| `Observation.method.text` | `OncogenicityPredictor v1 (https://github.com/rhdolin/oncogenicity-predictor)` | same form, with the full version, e.g. `OncogenicityPredictor v2.0.0 (https://github.com/rhdolin/oncogenicity-predictor)` |
| `Observation.valueInteger`, `Observation.interpretation` | v1 values | may differ for some variants; the same structure |
| `Observation.component` | score-contributing evidence | same structure; the evidence codes present, their scores, and their statement text may differ |
| `Observation.dataAbsentReason` | present when a prediction was unavailable | same; expected to occur less often |
| Batch `Bundle` | one Observation per variant | unchanged; each Observation carries its own `tumor-type` extension when supplied |

`/summarizeEvidence` gains fields (e.g. `tumorType`, `algorithmVersion`, `annotationError`, more provenance), but the MTB app displays its output as-is, so no MTB change is needed.

### MTB app actions

- **Read the predictor version from `Observation.method.coding[0].version`** (e.g. `2.0.0`). Don't parse it from `method.text`.
- **Display the tumor type** from the `tumor-type` extension if the app shows prediction context.
- **Ignore unknown extensions** safely, per normal FHIR practice.
- **Update MTB app documentation and UI text** that describes the predictor or its version, e.g. the oncogenicity predictor dialog box, which states "v1". Where practical, show the version from `Observation.method.coding[0].version` rather than hard-coding it, so future versions need no text change.

### Gene list: apply the same solution in the MTB app

The MTB app currently ships the OncoKB Cancer Gene List (`genomics-operations/genomics-apps/mtb-app/public/data/OncoKB_CancerGeneList.tsv`). The predictor now uses the same list for gene roles (5.1; OncoKB permission received 2026-12-03, no conditions).

- Keep both on the **same list version**, and refresh them together, so gene roles stay consistent between the predictor and the app.
- Consider adopting the predictor's provenance manifest (download date, data version, checksum) in the MTB app as well.

### Revisit storage and purging of prediction results in the FHIR server

With formal predictor versioning (section 4), revisit how the MTB app stores and purges prediction Observations in its FHIR server. Questions to settle:

- **Identifying the version:** how stored predictions are tied to the version that produced them, e.g. from `Observation.method.coding[0].version`, or a searchable tag or identifier.
- **On upgrade:** what happens to v1 predictions when v2 is deployed: keep, mark superseded, purge, or regenerate.
- **Retention:** whether results from older versions are kept for audit or comparison.
