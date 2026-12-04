# v2 Evaluation Review

Date: 2026-12-04. Algorithm: `2.0.0-dev` (branch `v2`). Baseline: the v1 outputs in `evaluation/output/` (v1.0.0, 2026-09-22).

Full per-variant detail, with the cause of every change, is in [comparison-v1-v2.md](comparison-v1-v2.md), produced by `evaluation/compareVersions.py`. Thresholds were not adjusted after seeing results (design section 6).

## Summary

| Reference set | Rows | Unavailable (v1 → v2) | Category agreement (v1 → v2) | Like-for-like agreement (v1 → v2) | Oncogenic undercalls (v1 → v2) |
| --- | ---: | --- | --- | --- | --- |
| Horak | 94 | 0 → 0 | 71.3% → **78.7%** | 72.3% → 78.7% | 24 → **14** |
| OncoV1Manual | 135 | 0 → 0 | 71.9% → **80.7%** | 71.9% → 80.7% | 29 → **14** |
| ClinVar | 316 | 20 → **0** | 88.2% → 88.0% | 88.2% → 87.5% | 25 → **19** |

"Like-for-like" uses only the rows evaluable in both runs. Category agreement compares Benign/Likely Benign, VUS, and Likely Oncogenic/Oncogenic.

- **Undercalling, the main v1 weakness, fell from 78 to 47 variants:** 31 rescues against roughly 25 expected, and only 1 new undercall.
- **ClinVar agreement is essentially unchanged.** The 20 rows that failed annotation in v1 now all evaluate (VEP retry). Most new ClinVar disagreements come from the reference snapshot being older than current ClinVar (see below), not from v2 rules.
- **Two pre-existing v1 bugs were found and fixed during the evaluation** (CADD source, ClinVar isoform-alias matching), plus one regression introduced by the second fix.

## Rescues by cause (31)

| Cause | Rescues | Expected (design section 8) |
| --- | ---: | --- |
| OncoKB gene roles (5.1) | 12 | ~14 |
| Dual-role OVS1 policy (5.1) | 3 | 1 |
| Hotspot supplement (5.7), alone or with another cause | 9 | 8 |
| CIViC assertions (5.8), alone or with the supplement | 3 | 4 (corrected to 2; see below) |
| ClinVar match changes (classifications since baseline, matching fixes) | 6 | not modelled |
| CADD correction | 4 | not modelled |

The OncoKB-role and dual-role rescues are all in OncoV1Manual, which tends to overcall (design section 8 caveats).

## New disagreements

**New undercall (1):** KRAS `NC_000012.12:g.25245350_25245351delinsAA` (Oncogenic → VUS 5). The supplement upgrades OP3 to OS3, which OS1 then suppresses, losing one point. This interaction effect was predicted in design section 5.7.

**New overcalls (12)**, references VUS:

| Variant | Set | v2 | Cause | Assessment |
| --- | --- | --- | --- | --- |
| PIK3CA H1047Q | Horak, ClinVar | Likely Oncogenic (6) | hotspot supplement | predicted in 5.7 |
| EZH2 splice acceptor `NC_000007.13:g.148544399T>G` | Horak | Oncogenic (10) | dual-role OVS1 | accepted as designed (EZH2 is ONCOGENE_AND_TSG in OncoKB) |
| MAGI2 `NC_000007.14:g.78343923del` | OncoV1Manual | Likely Oncogenic (9) | OncoKB roles (TSG) | predicted in 5.1 |
| ERBB3 `NC_000012.12:g.56088823C>T` | OncoV1Manual | Likely Oncogenic (8) | ClinVar match + supplement | |
| BRAF G596R, TP53 A276D, TP53 P177L | ClinVar | Likely Oncogenic | ClinVar now classifies these exact variants as likely oncogenic | reference snapshot is out of date |
| PTEN `87864487A>C`, `87952122T>C` | ClinVar | Likely Oncogenic | ClinMAVE protein-level match | functional data for the same amino-acid change |
| TP53 `7673847A>C`, `7674859C>A` | ClinVar | Likely Oncogenic | correct CADD (19.4, 35.0) now supports OP1 | |

**Moved toward benign (2):** PTEN L182S (Horak) to Likely Benign through a ClinMAVE protein-level match (SBS2), and ARAF `NC_000023.11:g.47563295C>A` (OncoV1Manual) to Likely Benign once OncoKB's oncogene role let a ClinMAVE "functionally normal" result apply.

## Issues found and fixed during the evaluation

1. **CADD came from dbNSFP, not the CADD plugin (v1 bug).** The VEP request sent `CADD=true`, which does not enable Ensembl's CADD plugin (`CADD=1` does). `cadd_phred` came from dbNSFP's same-named field, which in Ensembl 116 is wrong for many variants and always too low when wrong. For example, KRAS Q61K returned 2.8 against official CADD v1.7's 35. Of 35 ClinVar variants whose CADD differed between runs, the v1 run matched official CADD for 17 and the first v2 run for 16. Fixed: `CADD=1`, CADD only from plugin output, with a dedicated CADD-only request as fallback. Verified live: 36 of 36 variants match official CADD v1.7. **The v1 baseline still contains the wrong values,** so 25 changes are attributed to this correction rather than to a v2 design change.
2. **ClinVar OS1/OM4 matched isoform aliases (v1 bug).** ClinVar's `protein_change` lists residue numbers from every isoform, so TP53 E339* (nonsense) matched E180K for OM4. Fixed: records are compared on the protein change in their title (preferred transcript), and OM4 requires a missense candidate.
3. **Regression from fix 2.** The first version of the title parser only read substitutions, so in-frame indels (PIK3CA E110del, TP53 L252del) lost OS1. Fixed and covered by tests.
4. **Reference-list typo.** `variantListMaster.csv` had `NM_004333.6: c.1406G>A` (stray space). Corrected.

## Caveats

- **ClinVar reference is a snapshot.** Current ClinVar classifies several reference-VUS variants as likely oncogenic, and our predictive lane queries live ClinVar, so these appear as overcalls. ClinVar results also carry the known circularity: ClinVar feeds the predictive lane.
- **CIViC circularity:** in Horak, 16 variants are established by CIViC. Agreement is 78.7% with them and 76.9% without. In ClinVar, 7 variants: 87.5% with, 87.2% without.
- **Upstream data drift:** VEP, CADD and ClinVar change over time, so some differences from the September baseline are not caused by v2.
- **The expected-results table overestimated CIViC.** BRAF D594N and V600K get OS1 from CIViC, but OS1 suppresses the OS3 they already had, so their scores do not change.

## Outputs

`evaluation/output/v2/`: `oncogenicityPredictions-vs-<set>.csv`, `metrics-category-based-vs-<set>.csv`, `metrics-score-based-vs-<set>.csv`, `evaluation-metadata-vs-<set>.json` (algorithm version, data snapshot dates), and `comparison-v1-v2.md`.
