# Hotspot supplement (cBioPortal)

- Design: docs/v2-design.md section 5.7
- Snapshot date: 2026-12-03
- Source: cBioPortal public API (patients deduplicated across cohorts)
- Cohorts (selected by rule: largest public pan-cancer cohort + largest public cohort per AML, MDS, CLL, DLBCL): msk_impact_50k_2026, aml_target_gdc, mds_mskcc_2020, cll_broad_2022, dlbcl_duke_2017
- Genes: OncoKB Cancer Gene List genes with Gene Type ONCOGENE, TSG, or ONCOGENE_AND_TSG
- Variants: single-residue protein changes (missense, nonsense); patients counted once across cohorts
- Rows kept: protein changes seen in >= 10 patients (can reach OM3/OS3). The supplement never supplies OP3; OP3 comes from Cancer Hotspots only.
- Columns: residue_patients = unique patients with any change at the residue; change_patients = unique patients with this exact change
- Rows: 1673
