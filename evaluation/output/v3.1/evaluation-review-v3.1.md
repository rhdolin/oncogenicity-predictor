# v3.1 Evaluation Review

Date: 2026-12-29. Algorithm: `3.0.0` with the functional-lane changes planned for 3.1.0. Baseline: `evaluation/output/v2/` (2.0.0-dev, 2026-12-04).

What changed since the baseline, all in the functional lane:

1. Results are filtered through the assay-scope table (`data/clinmave_assay_scope.csv`) before scoring — design doc section 6.1.
2. The lane reads a second cache, `data/clinmave_supplement/`, holding TERT and IDH1 — section 6.2.
3. Supplement rows are indexed by GRCh38 coordinate as well as transcript HGVS, so a variant with no coding HGVS can be matched — section 4.8.
4. A nonsense or frameshift variant in an oncogene with a unanimous loss-of-function result now applies `SBS2` −4 instead of scoring 0 — section 6.4.

The fourth changes no row in any of the three sets and was not re-run: none of the 545 variants carries an oncogene role together with a loss-of-function result, so none can reach the cell. Checked per variant against each row's `matchedData`, not assumed. Cache-wide the rule covers 4,061 variants across 58 genes, none of them represented here.

The third was added mid-evaluation. The first run showed the supplement changing nothing, because a promoter variant resolves to no gene symbol and no MANE coding HGVS and the lane therefore stopped before matching. Horak's set was re-run after the fix; the other two sets were not, because only TERT and IDH1 rows can be reached by the coordinate index and neither of those sets contains a variant it changes (checked per variant).

**Every curated data snapshot is identical to the baseline run** — ClinMAVE 2026-12-04, OncoKB v7.8, CIViC 2026-12-04, hotspots 2026-09-14. Nothing here is data drift. Thresholds were not adjusted after seeing results.

Per-variant detail is in [comparison-v2-v3.1.md](comparison-v2-v3.1.md), produced by `evaluation/compareVersions.py`.

## Summary

| Reference set | Rows | Unavailable | Category agreement (v2 → v3.1) | Oncogenic undercalls (v2 → v3.1) |
| --- | ---: | --- | --- | --- |
| Horak | 94 | 0 → 0 | 78.7% → **81.9%** | 14 → **11** |
| OncoV1Manual | 135 | 0 → 0 | 80.7% → **82.2%** | 14 → **13** |
| ClinVar | 316 | 0 → 0 | 88.0% → 88.0% | 19 → 19 |

19 rows changed out of 545: seven rescues, three new undercalls, one new overcall, eight moves within the oncogenic family. Agreement rose on two sets and held on the third.

## TERT: the supplement does what it was obtained for

| Variant | Horak reference | v2 | v3.1 |
| --- | --- | --- | --- |
| c.-124C>T (`NC_000005.10:g.1295113G>A`) | Likely Oncogenic, 9 | VUS, 5 | **Likely Oncogenic, 9** |
| c.-146C>T (`NC_000005.10:g.1295135G>A`) | Likely Oncogenic, 9 | VUS, 5 | **Likely Oncogenic, 9** |
| c.-124C>A (`NC_000005.9:g.1295228G>T`) | VUS, 5 | VUS, 5 | Likely Oncogenic, 9 |
| c.-245T>C (`NC_000005.9:g.1295349A>G`) | Benign, −8 | Benign, −8 | Benign, −8 |

Two exact rescues. c.-245T>C holds at Benign because the scope table excludes all four of its `No significant effect detected` rows — Horak applied no functional criterion to it either, so the agreement is on the reasoning and not only the number.

**c.-124C>A is the one new overcall, and the reference may be wrong.** Horak's supplement accepts OS2 for it, on the same "increased TERT expression" readout as the two rescues, yet the reference row in `variantListMaster.csv` records VUS, 5. Either that row is mis-transcribed or Horak's final call diverged from his own criterion table. Worth settling before it is counted against the lane.

**This result did not exist in the first run.** It needed the coordinate index. The first run had all the right data, correctly scoped, and reached none of it — the gap is written up as design doc section 4.8.

**IDH1 still contributes nothing,** for two independent reasons: its rows cite `NM_001282387.1` and `NM_001282386.1` against MANE `NM_005896.4` so they never match on transcript (design doc 4.5), and all 12 are `Functionally normal` on phenotypes the scope table excludes, so the coordinate fallback finds nothing admissible either.

## The other 16 rows: the assay-scope table

(`compareVersions.py` attributes most of these to "OncoKB gene roles (5.1)". That attribution is wrong — it is a heuristic written for the v2 comparison, and gene roles are identical between the two runs. Every row below was checked against the lane's own `matchedData`.)

Three mechanisms, in descending order of how comfortable they should make us:

### 1. An unsupportable SBS2 is withdrawn (5 rows)

Every matched row came from an assay whose readout does not bear on oncogenicity, so the lane now returns `not_available` instead of −4.

| Variant | Gene | Reference | v2 → v3.1 | Excluded rows |
| --- | --- | --- | --- | --- |
| `NM_004333.6:c.1780G>A` | BRAF | Oncogenic | VUS (2) → **Likely Oncogenic (6)** | 4 × T-cell activation (38093011) |
| `NM_000314.6:c.1061C>T` | PTEN | VUS | Likely Benign (−2) → **VUS (2)** | 4 × T-cell activation, 1 × PTEN abundance |
| `NC_000010.11:g.87894061C>T` | PTEN | Likely Oncogenic | VUS (2) → **Likely Oncogenic (6)** | same |
| `NC_000010.11:g.87952143G>A` | PTEN | Oncogenic | VUS (2) → **Likely Oncogenic (6)** | 4 × T-cell activation |
| `NC_000023.11:g.47563295C>A` | ARAF | VUS | Likely Benign (−2) → **VUS (2)** | 1 × Raf-like Ras-binding domain stability (39779847) |

All five move toward the reference. This is the case the table was built for.

### 2. A conflict dissolves and an abnormal result emerges (8 rows)

Rows that disagreed now agree, because the ones that disagreed were the ones that shouldn't have counted. Seven PTEN and one RHOA, all gaining OS2 +4:

`NM_000314.6:c.368A>G`, `NM_000314.6:c.392C>T`, `NC_000010.11:g.87894051G>A`, `g.87933127A>G`, `g.87933145G>A`, `g.87933147C>G`, `g.87961021A>G` (PTEN, loss-of-function survives), and `NC_000003.12:g.49375472C>T` (RHOA, gain-of-function survives).

Six are moves within the oncogenic family (Likely Oncogenic → Oncogenic), which change no category. Two are rescues from VUS. None move away from the reference.

### 3. A conflict dissolves and a lone normal result emerges (3 rows)

The same mechanism running the other way, and the one to watch.

| Variant | Gene | Reference | v2 → v3.1 | Surviving row |
| --- | --- | --- | --- | --- |
| `NM_006218.4:c.1357G>A` | PIK3CA | Likely Oncogenic | Likely Oncogenic (6) → **VUS (2)** | PIK3CA-mediated cellular proliferation in HAP1 |
| `NC_000003.12:g.179218303G>A` | PIK3CA | Oncogenic | Likely Oncogenic (6) → **VUS (2)** | same |
| `NC_000010.11:g.87952134G>A` | PTEN | Likely Oncogenic | Likely Oncogenic (7) → **VUS (3)** | lipid phosphatase activity in *E. coli* |

These are the three new undercalls, and they are not scope-table errors. In each case the excluded rows were PARP-inhibitor sensitivity or T-cell activation, correctly excluded; what remains is a single mechanism-relevant assay calling the variant normal. The table removed the conflict that had been suppressing a −4, and nothing stands between that lone result and a full-strength SBS2.

**This is design-doc 4.2, not a flaw in 6.1.** One uncontested study gets the same −4 as a well-replicated one, because we have no way to say "moderate". Two observations sharpen it:

- The surviving PTEN row is `lipid phosphatase activity in *E. coli*`. The assay reads out the right mechanism, which is why the table admits it, but a bacterial expression system is weak ground for a −4 in a human tumour.
- Both PIK3CA rows rest on the same dataset (dataset1284). One dataset is currently able to move a variant two categories.

Section 6.3 (merge conflicting evidence at reduced strength) was written for the case where two studies disagree. These rows show the gap is wider: a single study, uncontested, also needs a strength other than full. That is what the OddsPath values requested from ClinMAVE on 2026-12-29 would supply.

## Net assessment

- The scope table does what it was built to do. Of its 16 changed rows, 13 move toward the reference or stay inside the same category, and the 3 that move away do so through a mechanism the design doc already names and has an open recommendation for.
- The supplement now works for TERT: two exact rescues, one disagreement where the reference itself is suspect, and one correct hold on the reasoning as well as the number.
- Agreement improved on Horak (+3.2 points) and OncoV1Manual (+1.5) and was flat on ClinVar. These are small numbers on small sets; the mechanism analysis above is better evidence than the percentages.
- **The benign direction is barely testable.** Of the 545 rows, 20 carry a benign-side reference classification (14 Benign, 6 Likely Benign) against 356 oncogenic-side, so a change that mostly withdraws wrongly-benign calls cannot be validated by these numbers. The 229,759 cache-wide SBS2 calls that the table reduces to 96,814 are not represented here at all.
- **The oncogene-null rule is unmeasurable here, and that is the expected result**, not a disappointment: 4,061 cache-wide variants, 0 in the reference sets. It rests on the framework argument — a truncated protein cannot be constitutively activating — and on OncoKB's gene role, which every other role-dependent criterion in the predictor already relies on. It cannot be validated by these numbers and should not be judged by them.
- The coordinate index covers the supplement only. Extending it to the main cache is what design doc 6.5 needs for indel matching, and is now a smaller job than when it was written.

## Caveats

- **93% of `variantListMaster.csv` is OncoVI algorithm output**, not human curation. These three sets are the curated 2.7% (Horak 94, OncoVI manual validation 135, ClinVar 316) plus ClinVar, which is itself mostly one-star and feeds our own predictive lane. "Agreement" here is agreement with other predictions as much as with truth.
- **CIViC circularity:** Horak agreement is 80.9% with the 16 CIViC-established variants and 78.2% without; ClinVar 88.0% with, 87.7% without.
- The three new undercalls are PIK3CA and PTEN, both well-studied genes where a reference set is most likely to be right and we are most likely to be wrong. They deserve re-checking after 6.3 lands.
- **The metadata files record `algorithmVersion: 3.0.0`**, because `ALGORITHM_VERSION` had not been bumped when the run was made. These are 3.1.0-candidate results. (The v2 baseline has the same defect, recorded as `2.0.0-dev`.)
- **Horak was run twice**, before and after the coordinate index; the other two sets were run once, before it. That is sound only because no OncoV1Manual or ClinVar variant can reach a supplement row — verified per variant, not assumed.

## Outputs

`evaluation/output/v3.1/`: `oncogenicityPredictions-vs-<set>.csv`, `metrics-category-based-vs-<set>.csv`, `metrics-score-based-vs-<set>.csv`, `evaluation-metadata-vs-<set>.json`, and `comparison-v2-v3.1.md`.

Reproduce with:

```
M=evaluation/variantLists/variantListMaster.csv
O=evaluation/output/v3.1
python -m evaluation.runEvaluation --reference-set $M --source Horak --label Horak --output-dir $O
python -m evaluation.runEvaluation --reference-set $M --label OncoV1Manual --output-dir $O \
    --source "https://www.medrxiv.org/content/10.1101/2024.10.10.24315072v1.full (manual validation set)"
python -m evaluation.runEvaluation --reference-set $M --source ClinVar --label ClinVar --output-dir $O
python -m evaluation.compareVersions --baseline-dir evaluation/output/v2 --candidate-dir $O \
    --out $O/comparison-v2-v3.1.md
```

Note the `--reference-set` argument: the runner defaults to `variantList.csv`, which holds only a subset and silently yields zero rows for the Horak filter. Each set takes roughly 40 minutes for 94 variants; every variant makes live VEP and ClinVar calls.
