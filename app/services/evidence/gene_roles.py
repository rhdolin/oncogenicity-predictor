"""Shared gene-role classification helpers for evidence pipelines.

Gene roles come from the OncoKB Cancer Gene List (``data/OncoKB_CancerGeneList.tsv``,
docs/v2-design.md section 5.1): ``Gene Type`` ONCOGENE -> oncogene, TSG -> tumor
suppressor, ONCOGENE_AND_TSG -> both. Genes not in the list, or listed as
NEITHER, INSUFFICIENT_EVIDENCE, or blank, have no role.
"""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path

from app.models.tumor_types import TumorType
from app.services.utilities.oncokb_gene_list import (
    GENE_TYPE_BOTH,
    GENE_TYPE_ONCOGENE,
    GENE_TYPE_TSG,
    read_gene_list,
)


GENE_ROLE_DATA_PATH = Path(__file__).resolve().parents[3] / "data" / "OncoKB_CancerGeneList.tsv"

GENE_ROLE_ONCOGENE = "oncogene"
GENE_ROLE_TSG = "tsg"
GENE_ROLE_BOTH = "oncogene_and_tsg"
GENE_ROLE_NEITHER = "neither"

# Tumor-type-specific role for genes OncoKB marks ONCOGENE_AND_TSG. Read this as an
# exception list, not as coverage to be completed: of OncoKB's 68 dual-role genes only
# GATA3 has been curated, and the effect of adding a gene is narrower than it looks.
#
# For OVS1 the table is a *veto*, not a resolver. A dual-role gene absent from this table
# still receives OVS1 on null variants, via the dual-role policy in predictive.py
# (loss of function acts through the tumor suppressor role). Adding an entry can only
# *withdraw* OVS1, and only in the tumor types mapped to GENE_ROLE_ONCOGENE.
#
# Only the lanes that need a direction -- the ClinMAVE functional lane (OS2/SBS2) and
# OM2 for stop_lost -- gain anything from an entry, and only when the caller supplies a
# tumorType. With tumorType omitted, resolve_gene_role returns None before reaching here,
# so every entry in this table is inert.
#
# Keys must be TumorType literals (app/models/tumor_types.py).
DUAL_ROLE_TUMOR_TYPE_ROLE: dict[str, dict[str, str]] = {
    "GATA3": {
        "Peripheral T-Cell Lymphoma": GENE_ROLE_ONCOGENE,
        "T-Cell Acute Lymphoblastic Leukemia": GENE_ROLE_ONCOGENE,
        "Hodgkin Lymphoma": GENE_ROLE_ONCOGENE,
        "Neuroblastoma": GENE_ROLE_ONCOGENE,
        "T-Cell Lymphoblastic Lymphoma": GENE_ROLE_ONCOGENE,
        "Breast Cancer": GENE_ROLE_TSG,
        "Urothelial Carcinoma": GENE_ROLE_TSG,
        "Bladder Carcinoma": GENE_ROLE_TSG,
        "Renal Cell Carcinoma": GENE_ROLE_TSG,
        "Parathyroid Carcinoma": GENE_ROLE_TSG,
    }
}


ONCOKB_GENE_TYPE_TO_ROLE = {
    GENE_TYPE_ONCOGENE: GENE_ROLE_ONCOGENE,
    GENE_TYPE_TSG: GENE_ROLE_TSG,
    GENE_TYPE_BOTH: GENE_ROLE_BOTH,
}


@lru_cache(maxsize=1)
def load_gene_roles() -> dict[str, str | None]:
    return {
        gene.symbol.upper(): ONCOKB_GENE_TYPE_TO_ROLE.get(gene.gene_type)
        for gene in read_gene_list(GENE_ROLE_DATA_PATH)
    }


def classify_base_gene_role(gene: str | None) -> str | None:
    if not gene:
        return None
    role = load_gene_roles().get(gene.upper())
    if role is None:
        return GENE_ROLE_NEITHER
    return role


def resolve_gene_role(gene: str | None, tumor_type: TumorType | None) -> str | None:
    base_role = classify_base_gene_role(gene)
    if base_role in {GENE_ROLE_ONCOGENE, GENE_ROLE_TSG, GENE_ROLE_NEITHER, None}:
        return base_role
    if tumor_type is None:
        return None
    return DUAL_ROLE_TUMOR_TYPE_ROLE.get((gene or "").upper(), {}).get(tumor_type)
