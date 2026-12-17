"""Single source of truth for the oncogenicity algorithm version.

Semantic versioning keyed to scoring behaviour (docs/v2-design.md section 4):

- major: any code change that can alter a score, evidence code, or classification,
  or a change that breaks existing API clients
- minor: output/API additions that change no score, and curated data refreshes
- patch: fixes with no intended scoring change, and docs

Used by the FastAPI app version, the FHIR ``Observation.method`` (coding version
and text), the ``algorithmVersion`` field of the evidence summary, and the
``/`` and ``/health`` responses. Changed only when a version is released: set
it to the new number in the commit that is tagged.
"""

ALGORITHM_NAME = "OncogenicityPredictor"
ALGORITHM_CODE = "oncogenicity-predictor"
ALGORITHM_VERSION = "3.0.0"
REPOSITORY_URL = "https://github.com/rhdolin/oncogenicity-predictor"
