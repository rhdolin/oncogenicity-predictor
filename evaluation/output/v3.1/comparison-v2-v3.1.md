# Evaluation comparison: baseline vs candidate

| Reference set | Rows | Unavailable (base → cand) | Category agreement, all rows (base → cand) | Like-for-like agreement (base → cand) | Oncogenic undercalls (base → cand) |
| --- | ---: | --- | --- | --- | --- |
| Horak | 94 | 0 → 0 | 74/94 (78.7%) → 77/94 (81.9%) | 74/94 (78.7%) → 77/94 (81.9%) | 14 → 11 |
| OncoV1Manual | 135 | 0 → 0 | 109/135 (80.7%) → 111/135 (82.2%) | 109/135 (80.7%) → 111/135 (82.2%) | 14 → 13 |
| ClinVar | 316 | 0 → 0 | 278/316 (88.0%) → 278/316 (88.0%) | 278/316 (88.0%) → 278/316 (88.0%) | 19 → 19 |

## Change counts

| Reference set | Rescues | New undercalls | New overcalls | Moves within oncogenic family | Changed rows |
| --- | ---: | ---: | ---: | ---: | ---: |
| Horak | 4 | 1 | 1 | 1 | 8 |
| OncoV1Manual | 1 | 0 | 0 | 0 | 2 |
| ClinVar | 2 | 2 | 0 | 5 | 9 |

## Changes by attributed cause (all sets)

- OncoKB gene roles (5.1): 14
- unattributed - investigate: 5

## CIViC circularity check

- Horak: 16 variants established by CIViC; like-for-like candidate agreement 77/94 (81.9%) with them, 62/78 (79.5%) without
- OncoV1Manual: 0 variants established by CIViC; like-for-like candidate agreement 111/135 (82.2%) with them, 111/135 (82.2%) without
- ClinVar: 7 variants established by CIViC; like-for-like candidate agreement 278/316 (88.0%) with them, 271/309 (87.7%) without

## Changed classifications: Horak

| Variant | Gene | Reference | Baseline | Candidate | Lanes (base → cand, Δ) | Attributed to |
| --- | --- | --- | --- | --- | --- | --- |
| `NM_004333.6:c.1780G>A` | BRAF | Oncogenic | VUS (2) | Likely Oncogenic (6) | functional: SBS2 → not_available (+4) | unattributed - investigate |
| `NM_006218.4:c.1357G>A` | PIK3CA | Likely Oncogenic | Likely Oncogenic (6) | VUS (2) | functional: 0 → SBS2 (-4) | OncoKB gene roles (5.1): None -> oncogene |
| `NM_000314.6:c.1061C>T` | PTEN | VUS | Likely Benign (-2) | VUS (2) | functional: SBS2 → not_available (+4) | unattributed - investigate |
| `NM_000314.6:c.368A>G` | PTEN | Likely Oncogenic | Likely Oncogenic (6) | Oncogenic (10) | functional: 0 → OS2 (+4) | OncoKB gene roles (5.1): None -> tsg |
| `NM_000314.6:c.392C>T` | PTEN | Likely Oncogenic | VUS (2) | Likely Oncogenic (6) | functional: 0 → OS2 (+4) | OncoKB gene roles (5.1): None -> tsg |
| `NC_000005.10:g.1295113G>A` | TERT | Likely Oncogenic | VUS (5) | Likely Oncogenic (9) | functional: not_available → OS2 (+4) | OncoKB gene roles (5.1): None -> oncogene |
| `NC_000005.10:g.1295135G>A` | TERT | Likely Oncogenic | VUS (5) | Likely Oncogenic (9) | functional: not_available → OS2 (+4) | OncoKB gene roles (5.1): None -> oncogene |
| `NC_000005.9:g.1295228G>T` | TERT | VUS | VUS (5) | Likely Oncogenic (9) | functional: not_available → OS2 (+4) | OncoKB gene roles (5.1): None -> oncogene |

## Changed classifications: OncoV1Manual

| Variant | Gene | Reference | Baseline | Candidate | Lanes (base → cand, Δ) | Attributed to |
| --- | --- | --- | --- | --- | --- | --- |
| `NC_000023.11:g.47563295C>A` | ARAF | VUS | Likely Benign (-2) | VUS (2) | functional: SBS2 → not_available (+4) | unattributed - investigate |
| `NC_000003.12:g.49375472C>T` | RHOA | Oncogenic | VUS (3) | Likely Oncogenic (7) | functional: 0 → OS2 (+4) | OncoKB gene roles (5.1): None -> oncogene |

## Changed classifications: ClinVar

| Variant | Gene | Reference | Baseline | Candidate | Lanes (base → cand, Δ) | Attributed to |
| --- | --- | --- | --- | --- | --- | --- |
| `NC_000003.12:g.179218303G>A` | PIK3CA | Oncogenic | Likely Oncogenic (6) | VUS (2) | functional: 0 → SBS2 (-4) | OncoKB gene roles (5.1): None -> oncogene |
| `NC_000010.11:g.87894051G>A` | PTEN | Likely Oncogenic | Likely Oncogenic (8) | Oncogenic (12) | functional: 0 → OS2 (+4) | OncoKB gene roles (5.1): None -> tsg |
| `NC_000010.11:g.87894061C>T` | PTEN | Likely Oncogenic | VUS (2) | Likely Oncogenic (6) | functional: SBS2 → not_available (+4) | unattributed - investigate |
| `NC_000010.11:g.87933127A>G` | PTEN | Oncogenic | Likely Oncogenic (6) | Oncogenic (10) | functional: 0 → OS2 (+4) | OncoKB gene roles (5.1): None -> tsg |
| `NC_000010.11:g.87933145G>A` | PTEN | Likely Oncogenic | Likely Oncogenic (6) | Oncogenic (10) | functional: 0 → OS2 (+4) | OncoKB gene roles (5.1): None -> tsg |
| `NC_000010.11:g.87933147C>G` | PTEN | Oncogenic | Likely Oncogenic (6) | Oncogenic (10) | functional: 0 → OS2 (+4) | OncoKB gene roles (5.1): None -> tsg |
| `NC_000010.11:g.87952134G>A` | PTEN | Likely Oncogenic | Likely Oncogenic (7) | VUS (3) | functional: 0 → SBS2 (-4) | OncoKB gene roles (5.1): None -> tsg |
| `NC_000010.11:g.87952143G>A` | PTEN | Oncogenic | VUS (2) | Likely Oncogenic (6) | functional: SBS2 → not_available (+4) | unattributed - investigate |
| `NC_000010.11:g.87961021A>G` | PTEN | Likely Oncogenic | Likely Oncogenic (6) | Oncogenic (10) | functional: 0 → OS2 (+4) | OncoKB gene roles (5.1): None -> tsg |
