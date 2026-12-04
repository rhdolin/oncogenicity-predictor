# Evaluation comparison: baseline vs candidate

| Reference set | Rows | Unavailable (base → cand) | Category agreement, all rows (base → cand) | Like-for-like agreement (base → cand) | Oncogenic undercalls (base → cand) |
| --- | ---: | --- | --- | --- | --- |
| Horak | 94 | 0 → 0 | 67/94 (71.3%) → 74/94 (78.7%) | 68/94 (72.3%) → 74/94 (78.7%) | 24 → 14 |
| OncoV1Manual | 135 | 0 → 0 | 97/135 (71.9%) → 109/135 (80.7%) | 97/135 (71.9%) → 109/135 (80.7%) | 29 → 14 |
| ClinVar | 316 | 20 → 0 | 261/296 (88.2%) → 278/316 (88.0%) | 261/296 (88.2%) → 259/296 (87.5%) | 25 → 19 |

## Change counts

| Reference set | Rescues | New undercalls | New overcalls | Moves within oncogenic family | Changed rows |
| --- | ---: | ---: | ---: | ---: | ---: |
| Horak | 9 | 0 | 2 | 0 | 12 |
| OncoV1Manual | 15 | 0 | 2 | 3 | 21 |
| ClinVar | 7 | 1 | 8 | 20 | 56 |

## Changes by attributed cause (all sets)

- CADD correction (plugin instead of dbNSFP): 25
- annotation recovered (VEP retry, 5.5): 20
- hotspot supplement (5.7): 18
- ClinVar match (classification changes since baseline, or title-based matching fix): 16
- OncoKB gene roles (5.1): 14
- dual-role OVS1 policy (5.1): 4
- ClinMAVE protein-level match (5.2): 4
- CIViC assertion (5.8): 3
- interaction rule (suppression changed): 1

## CIViC circularity check

- Horak: 16 variants established by CIViC; like-for-like candidate agreement 74/94 (78.7%) with them, 60/78 (76.9%) without
- OncoV1Manual: 0 variants established by CIViC; like-for-like candidate agreement 109/135 (80.7%) with them, 109/135 (80.7%) without
- ClinVar: 7 variants established by CIViC; like-for-like candidate agreement 259/296 (87.5%) with them, 252/289 (87.2%) without

## Changed classifications: Horak

| Variant | Gene | Reference | Baseline | Candidate | Lanes (base → cand, Δ) | Attributed to |
| --- | --- | --- | --- | --- | --- | --- |
| `NM_004333.6:c.1457_1471del15` | BRAF | Oncogenic | VUS (4) | Likely Oncogenic (6) | predictive: OM2 → OS1 (+2) | ClinVar match (classification changes since baseline, or title-based matching fix) |
| `NC_000007.13:g.148544399T>G` | EZH2 | VUS | VUS (2) | Oncogenic (10) | predictive: 0 → OVS1 (+8) | dual-role OVS1 policy (5.1) |
| `NM_004456.4:c.1937A>T` | EZH2 | Oncogenic | VUS (4) | Likely Oncogenic (6) | hotspots: OM3 (suppressed) → OS3 (+4); predictive: OM4 → OM4 (suppressed) (-2) | CIViC assertion (5.8); hotspot supplement (5.7) |
| `NM_004456.4:c.2045C>G` | EZH2 | Likely Oncogenic | VUS (2) | Likely Oncogenic (6) | predictive: 0 → OS1 (+4) | CIViC assertion (5.8) |
| `NM_004119.3:c.2503G>C` | FLT3 | Oncogenic | VUS (3) | Likely Oncogenic (6) | hotspots: OP3 → OS3 (+3) | hotspot supplement (5.7) |
| `NM_004119.3:c.2503G>T` | FLT3 | Oncogenic | VUS (4) | Likely Oncogenic (6) | hotspots: OM3 → OS3 (suppressed) (-2); predictive: 0 → OS1 (+4) | CIViC assertion (5.8); hotspot supplement (5.7) |
| `NM_004119.3:c.2504A>T` | FLT3 | Oncogenic | VUS (3) | Likely Oncogenic (6) | hotspots: OP3 → OS3 (+3) | hotspot supplement (5.7) |
| `NM_004119.3:c.2505T>A` | FLT3 | Likely Oncogenic | VUS (3) | Likely Oncogenic (6) | hotspots: OP3 → OS3 (+3) | hotspot supplement (5.7) |
| `NM_006218.4:c.3141T>G` | PIK3CA | VUS | VUS (5) | Likely Oncogenic (6) | hotspots: OP3 → OS3 (+3); predictive: OM4 → OM4 (suppressed) (-2) | ClinVar match (classification changes since baseline, or title-based matching fix); hotspot supplement (5.7) |
| `NM_000314.6:c.545T>C` | PTEN | VUS | VUS (2) | Likely Benign (-2) | functional: not_available → SBS2 (-4) | ClinMAVE protein-level match (5.2) |
| `NM_000321.2:c.1981C>T` | RB1 | Likely Oncogenic | VUS (2) | Likely Oncogenic (8) | hotspots: 0 → OM3 (+2); predictive: 0 → OS1 (+4) | ClinVar match (classification changes since baseline, or title-based matching fix); hotspot supplement (5.7) |
| `NM_000546.5:c.538G>A` | TP53 | Likely Oncogenic | VUS (5) | Likely Oncogenic (8) | computational: 0 → OP1 (+1); hotspots: 0 → OM3 (+2) | CADD correction (plugin instead of dbNSFP): 1.1 -> 26.8; hotspot supplement (5.7) |

## Changed classifications: OncoV1Manual

| Variant | Gene | Reference | Baseline | Candidate | Lanes (base → cand, Δ) | Attributed to |
| --- | --- | --- | --- | --- | --- | --- |
| `NC_000016.10:g.89280652del` | ANKRD11 | Oncogenic | VUS (1) | Likely Oncogenic (9) | predictive: 0 → OVS1 (+8) | OncoKB gene roles (5.1): neither -> tsg |
| `NC_000023.11:g.47563295C>A` | ARAF | VUS | VUS (2) | Likely Benign (-2) | functional: not_available → SBS2 (-4) | OncoKB gene roles (5.1): None -> oncogene |
| `NC_000002.12:g.214730409A>G` | BARD1 | Oncogenic | VUS (2) | Oncogenic (10) | predictive: not_available → OVS1 (+8) | OncoKB gene roles (5.1): oncogene_and_tsg -> tsg |
| `NC_000002.12:g.111142377G>A` | BCL2L11 | Oncogenic | VUS (1) | Likely Oncogenic (9) | predictive: 0 → OVS1 (+8) | OncoKB gene roles (5.1): neither -> tsg |
| `NC_000017.11:g.39470877A>G` | CDK12 | Oncogenic | VUS (2) | Oncogenic (10) | predictive: 0 → OVS1 (+8) | OncoKB gene roles (5.1): neither -> tsg |
| `NC_000006.12:g.93243528dup` | EPHA7 | Oncogenic | VUS (1) | Likely Oncogenic (9) | predictive: 0 → OVS1 (+8) | dual-role OVS1 policy (5.1) |
| `NC_000012.12:g.56088823C>T` | ERBB3 | VUS | VUS (3) | Likely Oncogenic (8) | hotspots: OP3 → OM3 (+1); predictive: 0 → OS1 (+4) | ClinVar match (classification changes since baseline, or title-based matching fix); hotspot supplement (5.7) |
| `NC_000019.10:g.45421231G>A` | ERCC1 | Oncogenic | VUS (2) | Oncogenic (10) | predictive: 0 → OVS1 (+8) | OncoKB gene roles (5.1): neither -> tsg |
| `NC_000019.10:g.45423780C>G` | ERCC1 | Oncogenic | VUS (2) | Oncogenic (10) | predictive: 0 → OVS1 (+8) | OncoKB gene roles (5.1): neither -> tsg |
| `NC_000002.12:g.58159795_58159798dup` | FANCL | Oncogenic | VUS (1) | Likely Oncogenic (9) | predictive: 0 → OVS1 (+8) | OncoKB gene roles (5.1): neither -> tsg |
| `NC_000007.14:g.152187370T>A` | KMT2C | Oncogenic | VUS (2) | Oncogenic (10) | predictive: 0 → OVS1 (+8) | OncoKB gene roles (5.1): neither -> tsg |
| `NC_000007.14:g.152273764del` | KMT2C | Oncogenic | VUS (1) | Likely Oncogenic (9) | predictive: 0 → OVS1 (+8) | OncoKB gene roles (5.1): neither -> tsg |
| `NC_000007.14:g.78343923del` | MAGI2 | VUS | VUS (1) | Likely Oncogenic (9) | predictive: 0 → OVS1 (+8) | OncoKB gene roles (5.1): neither -> tsg |
| `NC_000008.11:g.89953444del` | NBN | Oncogenic | VUS (1) | Likely Oncogenic (9) | predictive: 0 → OVS1 (+8) | OncoKB gene roles (5.1): neither -> tsg |
| `NC_000019.10:g.15170744_15170751dup` | NOTCH3 | Oncogenic | VUS (1) | Likely Oncogenic (9) | predictive: 0 → OVS1 (+8) | dual-role OVS1 policy (5.1) |
| `NC_000003.12:g.179199103G>A` | PIK3CA | Oncogenic | VUS (4) | Likely Oncogenic (6) | hotspots: OM3 (suppressed) → OS3 (+4); predictive: OM4 → OM4 (suppressed) (-2) | ClinVar match (classification changes since baseline, or title-based matching fix); hotspot supplement (5.7) |
| `NC_000008.11:g.116848967_116848979del` | RAD21 | Oncogenic | VUS (1) | Likely Oncogenic (9) | predictive: 0 → OVS1 (+8) | OncoKB gene roles (5.1): neither -> tsg |
| `NC_000017.11:g.7673812A>G` | TP53 | Oncogenic | Likely Oncogenic (9) | Oncogenic (10) | hotspots: OP3 → OS3 (suppressed) (-1); predictive: OM4 → OS1 (+2) | ClinVar match (classification changes since baseline, or title-based matching fix); hotspot supplement (5.7) |
| `NC_000017.11:g.7674887C>T` | TP53 | Oncogenic | Likely Oncogenic (9) | Oncogenic (10) | hotspots: OP3 → OS3 (+3); predictive: OM4 → OM4 (suppressed) (-2) | ClinVar match (classification changes since baseline, or title-based matching fix); hotspot supplement (5.7) |
| `NC_000017.11:g.7675236A>G` | TP53 | Oncogenic | Likely Oncogenic (9) | Oncogenic (10) | hotspots: OP3 → OS3 (+3); predictive: OM4 → OM4 (suppressed) (-2) | ClinVar match (classification changes since baseline, or title-based matching fix); hotspot supplement (5.7) |
| `NC_000007.14:g.152660728del` | XRCC2 | Oncogenic | VUS (1) | Likely Oncogenic (9) | predictive: 0 → OVS1 (+8) | OncoKB gene roles (5.1): neither -> tsg |

## Changed classifications: ClinVar

| Variant | Gene | Reference | Baseline | Candidate | Lanes (base → cand, Δ) | Attributed to |
| --- | --- | --- | --- | --- | --- | --- |
| `NC_000007.14:g.140753349C>G` | BRAF | VUS | VUS (5) | Likely Oncogenic (6) | hotspots: OP3 → OM3 (suppressed) (-1); predictive: 0 → OS1 (+4); om1: OM1 → OM1 (suppressed) (-2) | ClinVar match (classification changes since baseline, or title-based matching fix); hotspot supplement (5.7); interaction rule (suppression changed) |
| `NC_000007.14:g.140778038_140778052del` | BRAF | Oncogenic | unavailable | Likely Oncogenic (6) | population: not_available → OP4 (+1); hotspots: not_available → OP3 (+1); predictive: not_available → OS1 (+4) | annotation recovered (VEP retry, 5.5) |
| `NC_000007.14:g.140850176C>T` | BRAF | VUS | unavailable | VUS (2) | population: not_available → OP4 (+1); computational: not_available → OP1 (+1) | annotation recovered (VEP retry, 5.5) |
| `NC_000007.14:g.148826536CT[3]` | EZH2 | Likely Oncogenic | VUS (1) | Likely Oncogenic (9) | predictive: 0 → OVS1 (+8) | dual-role OVS1 policy (5.1) |
| `NC_000012.12:g.25245350_25245351delinsAA` | KRAS | Oncogenic | Likely Oncogenic (6) | VUS (5) | hotspots: OP3 → OS3 (suppressed) (-1) | hotspot supplement (5.7) |
| `NC_000003.12:g.179199066G>A` | PIK3CA | VUS | unavailable | Likely Oncogenic (6) | population: not_available → OP4 (+1); computational: not_available → OP1 (+1); hotspots: not_available → OS3 (+4) | annotation recovered (VEP retry, 5.5) |
| `NC_000003.12:g.179199088G>A` | PIK3CA | Oncogenic | unavailable | Likely Oncogenic (6) | population: not_available → OP4 (+1); computational: not_available → OP1 (+1); predictive: not_available → OS1 (+4) | annotation recovered (VEP retry, 5.5) |
| `NC_000003.12:g.179210192T>C` | PIK3CA | Oncogenic | unavailable | Likely Oncogenic (6) | population: not_available → OP4 (+1); computational: not_available → OP1 (+1); predictive: not_available → OS1 (+4) | annotation recovered (VEP retry, 5.5) |
| `NC_000003.12:g.179234298T>G` | PIK3CA | VUS | VUS (5) | Likely Oncogenic (6) | hotspots: OP3 → OS3 (+3); predictive: OM4 → OM4 (suppressed) (-2) | ClinVar match (classification changes since baseline, or title-based matching fix); hotspot supplement (5.7) |
| `NC_000010.11:g.87864487A>C` | PTEN | VUS | VUS (2) | Likely Oncogenic (6) | functional: not_available → OS2 (+4) | ClinMAVE protein-level match (5.2) |
| `NC_000010.11:g.87894070T>C` | PTEN | Likely Oncogenic | Likely Oncogenic (6) | Oncogenic (10) | functional: not_available → OS2 (+4) | ClinMAVE protein-level match (5.2) |
| `NC_000010.11:g.87933190_87933202delinsTATTTATTACATATTTATT` | PTEN | VUS | unavailable | VUS (1) | population: not_available → OP4 (+1) | annotation recovered (VEP retry, 5.5) |
| `NC_000010.11:g.87933226G>T` | PTEN | Likely Oncogenic | unavailable | Oncogenic (10) | population: not_available → OP4 (+1); computational: not_available → OP1 (+1); predictive: not_available → OS1 (+4); functional: not_available → OS2 (+4) | annotation recovered (VEP retry, 5.5) |
| `NC_000010.11:g.87933233_87933252del` | PTEN | Likely Oncogenic | unavailable | Likely Oncogenic (9) | population: not_available → OP4 (+1); predictive: not_available → OVS1 (+8) | annotation recovered (VEP retry, 5.5) |
| `NC_000010.11:g.87933236G>T` | PTEN | Likely Oncogenic | unavailable | Oncogenic (10) | population: not_available → OP4 (+1); computational: not_available → OP1 (+1); predictive: not_available → OS1 (+4); functional: not_available → OS2 (+4) | annotation recovered (VEP retry, 5.5) |
| `NC_000010.11:g.87952122T>C` | PTEN | VUS | VUS (4) | Likely Oncogenic (8) | functional: not_available → OS2 (+4) | ClinMAVE protein-level match (5.2) |
| `NC_000010.11:g.87957979_87957983del` | PTEN | Likely Oncogenic | unavailable | Likely Oncogenic (9) | population: not_available → OP4 (+1); predictive: not_available → OVS1 (+8) | annotation recovered (VEP retry, 5.5) |
| `NC_000010.11:g.87958018dup` | PTEN | Likely Oncogenic | unavailable | Likely Oncogenic (9) | population: not_available → OP4 (+1); predictive: not_available → OVS1 (+8) | annotation recovered (VEP retry, 5.5) |
| `NC_000010.11:g.87965472A>C` | PTEN | Likely Oncogenic | VUS (4) | Likely Oncogenic (6) | predictive: OM2 → OS1 (+2) | ClinVar match (classification changes since baseline, or title-based matching fix) |
| `NC_000013.11:g.48376939G>T` | RB1 | Likely Oncogenic | unavailable | Oncogenic (10) | population: not_available → OP4 (+1); computational: not_available → OP1 (+1); predictive: not_available → OVS1 (+8) | annotation recovered (VEP retry, 5.5) |
| `NC_000013.11:g.48459708C>T` | RB1 | Likely Oncogenic | VUS (2) | Likely Oncogenic (8) | hotspots: 0 → OM3 (+2); predictive: 0 → OS1 (+4) | ClinVar match (classification changes since baseline, or title-based matching fix); hotspot supplement (5.7) |
| `NC_000005.10:g.1293391T>G` | TERT | VUS | unavailable | VUS (2) | population: not_available → OP4 (+1); computational: not_available → OP1 (+1) | annotation recovered (VEP retry, 5.5) |
| `NC_000017.11:g.7673534C>T` | TP53 | Oncogenic | Likely Oncogenic (9) | Oncogenic (10) | computational: 0 → OP1 (+1) | CADD correction (plugin instead of dbNSFP): 1.2 -> 28.3 |
| `NC_000017.11:g.7673552C>A` | TP53 | Likely Oncogenic | VUS (5) | Likely Oncogenic (6) | computational: 0 → OP1 (+1) | CADD correction (plugin instead of dbNSFP): 1.8 -> 42.0 |
| `NC_000017.11:g.7673610T>C` | TP53 | Oncogenic | unavailable | Oncogenic (10) | population: not_available → OP4 (+1); computational: not_available → OP1 (+1); predictive: not_available → OVS1 (+8) | annotation recovered (VEP retry, 5.5) |
| `NC_000017.11:g.7673700C>A` | TP53 | Likely Oncogenic | unavailable | Oncogenic (14) | population: not_available → OP4 (+1); computational: not_available → OP1 (+1); predictive: not_available → OVS1 (+8); functional: not_available → OS2 (+4) | annotation recovered (VEP retry, 5.5) |
| `NC_000017.11:g.7673767C>T` | TP53 | Oncogenic | Likely Oncogenic (9) | Oncogenic (10) | computational: 0 → OP1 (+1) | CADD correction (plugin instead of dbNSFP): 4.6 -> 27.9 |
| `NC_000017.11:g.7673779C>T` | TP53 | Oncogenic | Likely Oncogenic (9) | Oncogenic (10) | computational: 0 → OP1 (+1) | CADD correction (plugin instead of dbNSFP): 0.8 -> 27.4 |
| `NC_000017.11:g.7673789A>T` | TP53 | Oncogenic | Likely Oncogenic (9) | Oncogenic (10) | computational: 0 → OP1 (+1) | CADD correction (plugin instead of dbNSFP): 0.9 -> 36.0 |
| `NC_000017.11:g.7673793G>T` | TP53 | VUS | VUS (2) | Likely Oncogenic (6) | predictive: 0 → OS1 (+4) | ClinVar match (classification changes since baseline, or title-based matching fix) |
| `NC_000017.11:g.7673796C>A` | TP53 | Oncogenic | Likely Oncogenic (9) | Oncogenic (10) | computational: 0 → OP1 (+1) | CADD correction (plugin instead of dbNSFP): 7.2 -> 27.8 |
| `NC_000017.11:g.7673796C>T` | TP53 | Oncogenic | Likely Oncogenic (9) | Oncogenic (10) | computational: 0 → OP1 (+1) | CADD correction (plugin instead of dbNSFP): 1.0 -> 27.3 |
| `NC_000017.11:g.7673802C>T` | TP53 | Oncogenic | Likely Oncogenic (9) | Oncogenic (10) | computational: 0 → OP1 (+1) | CADD correction (plugin instead of dbNSFP): 1.0 -> 24.4 |
| `NC_000017.11:g.7673835C>A` | TP53 | VUS | Likely Oncogenic (8) | Oncogenic (12) | predictive: 0 → OS1 (+4) | ClinVar match (classification changes since baseline, or title-based matching fix) |
| `NC_000017.11:g.7673847A>C` | TP53 | VUS | VUS (5) | Likely Oncogenic (6) | computational: 0 → OP1 (+1) | CADD correction (plugin instead of dbNSFP): 7.5 -> 19.4 |
| `NC_000017.11:g.7674216C>A` | TP53 | Oncogenic | Likely Oncogenic (8) | Oncogenic (10) | computational: SBP1 → OP1 (+2) | CADD correction (plugin instead of dbNSFP): 2.6 -> 19.2 |
| `NC_000017.11:g.7674221G>A` | TP53 | Oncogenic | Likely Oncogenic (9) | Oncogenic (10) | computational: 0 → OP1 (+1) | CADD correction (plugin instead of dbNSFP): 1.3 -> 29.2 |
| `NC_000017.11:g.7674230C>A` | TP53 | Oncogenic | Likely Oncogenic (9) | Oncogenic (10) | computational: 0 → OP1 (+1) | CADD correction (plugin instead of dbNSFP): 1.8 -> 27.5 |
| `NC_000017.11:g.7674232C>T` | TP53 | Oncogenic | Likely Oncogenic (9) | Oncogenic (10) | computational: 0 → OP1 (+1) | CADD correction (plugin instead of dbNSFP): 2.3 -> 26.5 |
| `NC_000017.11:g.7674238C>A` | TP53 | Oncogenic | VUS (5) | Likely Oncogenic (6) | computational: 0 → OP1 (+1) | CADD correction (plugin instead of dbNSFP): 1.2 -> 27.4 |
| `NC_000017.11:g.7674859C>A` | TP53 | VUS | VUS (1) | Likely Oncogenic (6) | computational: 0 → OP1 (+1); hotspots: 0 → OS3 (+4) | CADD correction (plugin instead of dbNSFP): 1.7 -> 35.0; hotspot supplement (5.7) |
| `NC_000017.11:g.7674872T>C` | TP53 | Oncogenic | Likely Oncogenic (9) | Oncogenic (10) | computational: 0 → OP1 (+1) | CADD correction (plugin instead of dbNSFP): 4.3 -> 28.7 |
| `NC_000017.11:g.7674947A>G` | TP53 | Oncogenic | Likely Oncogenic (9) | Oncogenic (10) | computational: 0 → OP1 (+1) | CADD correction (plugin instead of dbNSFP): 6.3 -> 24.7 |
| `NC_000017.11:g.7675082G>A` | TP53 | VUS | VUS (1) | Likely Oncogenic (6) | computational: 0 → OP1 (+1); predictive: 0 → OS1 (+4) | CADD correction (plugin instead of dbNSFP): 1.7 -> 27.4; ClinVar match (classification changes since baseline, or title-based matching fix) |
| `NC_000017.11:g.7675085C>A` | TP53 | Oncogenic | unavailable | Oncogenic (10) | population: not_available → OP4 (+1); computational: not_available → OP1 (+1); predictive: not_available → OS1 (+4); functional: not_available → OS2 (+4) | annotation recovered (VEP retry, 5.5) |
| `NC_000017.11:g.7675089G>C` | TP53 | Oncogenic | Likely Oncogenic (9) | Oncogenic (10) | computational: 0 → OP1 (+1) | CADD correction (plugin instead of dbNSFP): 1.7 -> 27.0 |
| `NC_000017.11:g.7675137C>G` | TP53 | Oncogenic | Likely Oncogenic (9) | Oncogenic (10) | computational: 0 → OP1 (+1) | CADD correction (plugin instead of dbNSFP): 1.8 -> 23.6 |
| `NC_000017.11:g.7675142_7675147del` | TP53 | Likely Oncogenic | VUS (4) | Likely Oncogenic (6) | predictive: OM2 → OS1 (+2) | ClinVar match (classification changes since baseline, or title-based matching fix) |
| `NC_000017.11:g.7675160G>T` | TP53 | Likely Oncogenic | VUS (5) | Likely Oncogenic (6) | computational: 0 → OP1 (+1) | CADD correction (plugin instead of dbNSFP): 2.3 -> 24.7 |
| `NC_000017.11:g.7675190C>T` | TP53 | Oncogenic | unavailable | Oncogenic (10) | population: not_available → OP4 (+1); computational: not_available → OP1 (+1); predictive: not_available → OS1 (+4); functional: not_available → OS2 (+4) | annotation recovered (VEP retry, 5.5) |
| `NC_000017.11:g.7675193del` | TP53 | Likely Oncogenic | unavailable | Likely Oncogenic (9) | population: not_available → OP4 (+1); predictive: not_available → OVS1 (+8) | annotation recovered (VEP retry, 5.5) |
| `NC_000017.11:g.7675214A>T` | TP53 | Likely Oncogenic | unavailable | Oncogenic (16) | population: not_available → OP4 (+1); computational: not_available → OP1 (+1); hotspots: not_available → OM3 (+2); predictive: not_available → OVS1 (+8); functional: not_available → OS2 (+4) | annotation recovered (VEP retry, 5.5) |
| `NC_000017.11:g.7675216C>G` | TP53 | Likely Oncogenic | unavailable | Oncogenic (10) | population: not_available → OP4 (+1); computational: not_available → OP1 (+1); predictive: not_available → OS1 (+4); functional: not_available → OS2 (+4) | annotation recovered (VEP retry, 5.5) |
| `NC_000017.11:g.7675217T>C` | TP53 | Likely Oncogenic | Likely Oncogenic (9) | Oncogenic (10) | computational: 0 → OP1 (+1) | CADD correction (plugin instead of dbNSFP): 5.5 -> 32.0 |
| `NC_000017.11:g.7675992A>T` | TP53 | Likely Oncogenic | Likely Oncogenic (9) | Oncogenic (10) | computational: 0 → OP1 (+1) | CADD correction (plugin instead of dbNSFP): 7.5 -> 33.0 |
| `NC_000017.11:g.7675993C>G` | TP53 | Likely Oncogenic | Likely Oncogenic (9) | Oncogenic (10) | computational: 0 → OP1 (+1) | CADD correction (plugin instead of dbNSFP): 1.8 -> 33.0 |
