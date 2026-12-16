"""FastAPI application entrypoint for the oncogenicity predictor.

This file only owns app-level wiring such as metadata, router registration,
and lightweight service health endpoints. It does not contain variant
processing logic; that behavior lives in the route and service layers.
"""

import logging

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
        "Structural variants, submitted as VCF rows, are classified per gene they touch as Possibly "
        "oncogenic or VUS by `/predictSVOncogenicity`, with this project's own, unvalidated rules. "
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


class RedactSvQueryStringFilter(logging.Filter):
    """Drop the query string from access-log lines for GET /predictSVOncogenicity.

    Its query string carries the VCF row, whose ID column may hold a sample or
    case identifier (sv-oncogenicity-design.md), and uvicorn logs paths with
    their query strings. The row is echoed only to the caller, in the response.
    """

    def filter(self, record: logging.LogRecord) -> bool:
        args = record.args
        if isinstance(args, tuple) and len(args) >= 3 and isinstance(args[2], str):
            path, separator, _query = args[2].partition("?")
            if separator and path == "/predictSVOncogenicity":
                record.args = args[:2] + (f"{path}?[redacted]",) + args[3:]
        return True


_access_logger = logging.getLogger("uvicorn.access")
if not any(isinstance(existing, RedactSvQueryStringFilter) for existing in _access_logger.filters):
    _access_logger.addFilter(RedactSvQueryStringFilter())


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
