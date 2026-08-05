# Contributing to Drug-Target Interaction Visualizer

Thank you for your interest in contributing to the **Drug-Target Interaction Visualizer** platform!

## Code of Conduct
Please review and adhere to our [Code of Conduct](CODE_OF_CONDUCT.md) in all community interactions.

---

## Development Setup

1. **Clone the Repository**:
   ```bash
   git clone https://github.com/username/Drug-Target-Interaction-Visualizer.git
   cd Drug-Target-Interaction-Visualizer
   ```

2. **Backend Setup (Python 3.11+)**:
   ```bash
   python3 -m venv venv
   source venv/bin/activate
   pip install -r requirements.txt
   ```

3. **Frontend Setup (Node.js 18+)**:
   ```bash
   cd frontend
   npm install
   ```

---

## Code Quality Standards

Before submitting a Pull Request, verify that all static checks and unit tests pass:

```bash
# Python Format & Linting
ruff check --fix .
black .
mypy .

# Python Unit Tests & Coverage
python3 -m pytest --cov=. --cov-report=term-missing

# Frontend Build
cd frontend
npm run build
```

---

## Pull Request Guidelines

1. Create a feature branch off `main`: `git checkout -b feature/my-feature`.
2. Ensure commit messages follow Conventional Commits (`feat:`, `fix:`, `docs:`, `refactor:`).
3. Open a Pull Request with a clear summary of changes, rationale, and verification output.
