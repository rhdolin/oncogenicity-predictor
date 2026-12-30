"""Single source of truth for the oncogenicity algorithm version.

Semantic versioning keyed to scoring behaviour (docs/v2-design.md section 4):

- major: a change that breaks existing API clients, or a change in how a lane
  fundamentally decides - new or retired evidence criteria, a different basis for
  applying one, or a revised scoring threshold
- minor: scoring changes within an existing approach, output/API additions, and
  curated data refreshes
- patch: fixes with no intended scoring change, and docs

Used by the FastAPI app version, the FHIR ``Observation.method`` (coding version
and text), the ``algorithmVersion`` field of the evidence summary, and the
``/`` and ``/health`` responses. Changed only when a version is released: set
it to the new number in the commit that is tagged.
"""

ALGORITHM_NAME = "OncogenicityPredictor"
ALGORITHM_CODE = "oncogenicity-predictor"
ALGORITHM_VERSION = "3.1.0"
REPOSITORY_URL = "https://github.com/rhdolin/oncogenicity-predictor"
