import json
from pathlib import Path
R=Path(__file__).parents[1]
def test_contract():
 assert(R/".bb/dependencies.txt").read_text().strip()=="parc-edc";assert json.loads((R/"health/source-coverage.json").read_text())["thresholds"]["mapped_cell_coverage"]>=.7;assert json.loads((R/"health/ontology-policy.json").read_text())["min_score"]>=80
