# Testing Strategy
# Drug-Target Interaction Visualizer
## Version 4.0

**Document Version:** 1.0
**Status:** Active
**Last Updated:** August 2026

---

## 1. Testing Philosophy

Every module is tested at the unit and integration levels. API endpoints are tested via the Flask test client. The platform maintains ≥ 96% line coverage as a non-negotiable quality gate.

Tests must:
- Run without external dependencies (no Redis, no PubChem, no RDKit 3D conformer randomness)
- Be deterministic and reproducible
- Document expected scientific behavior, not just code paths
- Cover error paths and edge cases, not only happy paths

---

## 2. Test Architecture

```
tests/
├── conftest.py                    Shared fixtures (app, client, test molecules)
├── test_descriptors.py            RDKit descriptor calculation
├── test_druglikeness.py           Lipinski, Veber, Ghose, QED
├── test_functional_groups.py      SMARTS functional group detection
├── test_admet.py                  ADMET property prediction
├── test_protein.py                Protein sequence analysis
├── test_protein_embeddings.py     Sequence embedding
├── test_binding_affinity.py       Binding affinity prediction
├── test_virtual_screening.py      Multi-target screening
├── test_similarity.py             Tanimoto similarity search
├── test_repurposing.py            Drug repurposing engine
├── test_knowledge_graph.py        Graph operations, algorithms
├── test_graph_ranking.py          Scoring ensemble
├── test_simulation.py             MD simulation, trajectory, stability
├── test_lead_optimization.py      SAR, MMPA, scaffold, bioisosteres, optimization
├── test_routes.py                 Full API endpoint coverage
├── test_export.py                 Export formatters
├── test_validation.py             Input validation
└── test_cache.py                  Cache repository operations
```

---

## 3. Test Categories

### 3.1 Unit Tests

Test individual functions in isolation. No mocks of internal dependencies — use real RDKit molecules.

**Example:**
```python
# tests/test_descriptors.py
from services.descriptor_service import parse_smiles, calculate_descriptors

def test_calculate_descriptors_aspirin():
    mol = parse_smiles("CC(=O)OC1=CC=CC=C1C(=O)O")
    desc = calculate_descriptors(mol)
    assert desc["mw"] == pytest.approx(180.16, abs=0.1)
    assert desc["logp"] == pytest.approx(1.19, abs=0.1)
    assert desc["hbd"] == 0
    assert desc["hba"] == 4
```

---

### 3.2 Integration Tests

Test module composition: service calls AI modules, cache is populated.

**Example:**
```python
# tests/test_lead_optimization.py
from ai.lead_optimization import optimize_lead

def test_optimize_lead_returns_candidates():
    result = optimize_lead("CC(=O)OC1=CC=CC=C1C(=O)O", target_symbol="EGFR", top_n=5)
    assert "candidates" in result
    assert len(result["candidates"]) <= 5
    assert all(c["total_score"] >= 0.0 for c in result["candidates"])
    assert all(c["total_score"] <= 1.0 for c in result["candidates"])
```

---

### 3.3 API Tests

Test HTTP contracts: status codes, response shapes, error handling.

**Example:**
```python
# tests/test_routes.py
def test_analyze_sar_returns_200(client):
    resp = client.post(
        "/api/v1/analyze-sar",
        json={"smiles": "CC(=O)OC1=CC=CC=C1C(=O)O", "target_symbol": "EGFR"},
        content_type="application/json",
    )
    assert resp.status_code == 200
    data = resp.get_json()
    assert "activity_cliffs" in data
    assert "sar_trends" in data
    assert "optimization_vectors" in data

def test_analyze_sar_missing_smiles_returns_400(client):
    resp = client.post(
        "/api/v1/analyze-sar",
        json={},
        content_type="application/json",
    )
    assert resp.status_code == 400
```

---

### 3.4 Export Tests

Test output format correctness.

**Example:**
```python
# tests/test_export.py
from utils.export import export_sar_report

def test_export_sar_report_contains_key_sections(mock_sar_result):
    report = export_sar_report(mock_sar_result)
    assert "# SAR Analysis Report" in report
    assert "Activity Cliffs" in report
    assert "SAR Trends" in report
    assert "Optimization Vectors" in report
```

---

## 4. Standard Test Molecules

Defined in `conftest.py`:

```python
# Standard test SMILES
ASPIRIN = "CC(=O)OC1=CC=CC=C1C(=O)O"
IBUPROFEN = "CC(C)Cc1ccc(CC(C)C(=O)O)cc1"
CAFFEINE = "Cn1cnc2c1c(=O)n(C)c(=O)n2C"
PENICILLIN = "CC1(C)SC2C(NC1=O)C(=O)O"
INVALID_SMILES = "C1CC(C"   # Intentionally invalid
EMPTY_SMILES = ""
```

---

## 5. Coverage Requirements

| Module | Coverage Target |
|--------|----------------|
| `ai/` modules | ≥ 95% |
| `services/` | ≥ 97% |
| `api/routes.py` | ≥ 95% |
| `utils/` | ≥ 95% |
| `repository/` | ≥ 98% |
| **Overall** | **≥ 96%** |

---

## 6. Running Tests

### Full Test Suite

```bash
pytest --cov=. --cov-report=term-missing -v
```

### Specific Module

```bash
pytest tests/test_lead_optimization.py -v
```

### With HTML Coverage Report

```bash
pytest --cov=. --cov-report=html
open htmlcov/index.html
```

### Code Quality Gates

```bash
# Linting
ruff check .

# Formatting
black --check .

# Type checking
mypy . --ignore-missing-imports

# All gates (CI equivalent)
ruff check . && black --check . && mypy . --ignore-missing-imports && pytest --cov=. -q
```

---

## 7. Test Writing Guidelines

### DO

- Use `pytest.approx()` for floating-point comparisons
- Test both happy path and error path for every public function
- Verify `"model_type"` metadata field in AI responses
- Test cache hit/miss behavior in service tests
- Name tests descriptively: `test_{function}_{condition}_{expected_outcome}`

### DO NOT

- Mock RDKit molecule objects — use real SMILES
- Make real HTTP calls to PubChem in unit tests
- Use non-deterministic random seeds without fixing them
- Skip testing error branches (ValidationError, invalid SMILES, etc.)

---

## 8. CI Pipeline

```yaml
# .github/workflows/ci.yml
name: CI

on: [push, pull_request]

jobs:
  test:
    runs-on: ubuntu-latest
    steps:
      - uses: actions/checkout@v4
      - uses: actions/setup-python@v5
        with:
          python-version: "3.11"
      - run: pip install -r requirements.txt
      - run: ruff check .
      - run: black --check .
      - run: mypy . --ignore-missing-imports
      - run: pytest --cov=. --cov-report=xml -q
      - uses: codecov/codecov-action@v4
```

---

## 9. Test Count by Module (v3.7)

| Module | Tests |
|--------|-------|
| Descriptors + Drug-likeness | ~25 |
| ADMET | ~30 |
| Protein analysis | ~20 |
| Binding affinity | ~20 |
| Virtual screening | ~15 |
| Knowledge graph + ranking | ~25 |
| Repurposing | ~20 |
| MD simulation | ~30 |
| SAR + Lead optimization | ~126 |
| Routes (API) | ~40 |
| Export | ~20 |
| Validation + Cache | ~20 |
| **Total** | **~390+** |
