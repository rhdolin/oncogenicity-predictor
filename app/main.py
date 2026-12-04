"""FastAPI application entrypoint for the oncogenicity predictor.

This file only owns app-level wiring such as metadata, router registration,
and lightweight service health endpoints. It does not contain variant
processing logic; that behavior lives in the route and service layers.
"""

from fastapi import FastAPI

from app.api.routes import router as api_router
from app.services.data_snapshots import get_data_snapshots
from app.version import ALGORITHM_VERSION


app = FastAPI(
    title="Oncogenicity Predictor",
    description=(
        "Prototype API for oncogenicity prediction. The current implementation "
        "normalizes submitted variants through ClinGen, annotates them through "
        "Ensembl VEP, evaluates the currently implemented evidence pipelines, "
        "and exposes both an internal raw evidence summary endpoint plus FHIR "
        "Observation-style prediction responses. Submitted variants may be "
        "provided in HGVS or SPDI format, using an NCBI chromosome (NC_) or "
        "transcript (NM_) reference sequence; SPDI input is translated to HGVS "
        "through NCBI Variation Services before normalization. Evidence and prediction endpoints "
        "also support an optional tumorType input for context-dependent rules. "
        "When VEP annotation fails, the prediction endpoints still return an observation with a "
        "top-level data absent reason instead of failing the whole request. "
        "The algorithm version is reported by `/health` and in each Observation's "
        "`method.coding[0].version`; see CHANGELOG.md in the repository for changes by version.\n\n"
        "Click [here](https://github.com/rhdolin/oncogenicity-predictor) to see the github repo. "
        "Contact [info@Elimu.io](mailto:info@Elimu.io) for comments on this work."
    ),
    version=ALGORITHM_VERSION,
    openapi_tags=[
        {
            "name": "Public Interfaces",
            "description": "External prediction endpoints intended for public use.",
        },
        {
            "name": "Internal Interfaces",
            "description": "Internal and debugging endpoints that expose non-FHIR payloads.",
        },
        {
            "name": "Service",
            "description": "Lightweight service metadata and health endpoints.",
        },
    ],
)

app.include_router(api_router)


@app.get(
    "/",
    tags=["Service"],
    summary="Service overview",
    description="Returns a minimal status payload with the algorithm version and a link to the interactive API docs.",
)
def root() -> dict:
    """Return a minimal service overview with a link to the interactive docs."""
    return {
        "service": "oncogenicity-predictor",
        "status": "ok",
        "algorithmVersion": ALGORITHM_VERSION,
        "docs": "/docs",
    }


@app.get(
    "/health",
    tags=["Service"],
    summary="Health check",
    description=(
        "Returns a lightweight readiness response for uptime checks and Render health probes, "
        "with the algorithm version and the snapshot date of each curated data source."
    ),
)
def health() -> dict:
    """Return a lightweight readiness response for uptime checks."""
    return {"status": "ok", "algorithmVersion": ALGORITHM_VERSION, "dataSnapshots": get_data_snapshots()}
