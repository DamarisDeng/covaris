# Step 2: pyproject.toml and uv Setup

## Goal
Create a `uv`-managed project with all dependencies pinned.

## Tasks

### 2.1 Create pyproject.toml
```toml
[project]
name = "covaris"
version = "0.1.0"
description = "Shape conformity analysis for single-cell RNA-seq data"
readme = "README.md"
requires-python = ">=3.9"
license = {text = "MIT"}

dependencies = [
    "numpy>=1.24.0",
    "pandas>=2.0.0",
    "scipy>=1.10.0",
    "scikit-learn>=1.3.0",
    "scanpy>=1.9.0",
    "anndata>=0.9.0",
    "matplotlib>=3.7.0",
    "seaborn>=0.12.0",
    "tqdm>=4.65.0",
    "pyyaml>=6.0",
]

[project.optional-dependencies]
dev = [
    "jupyter>=1.0.0",
    "pytest>=7.3.0",
    "black>=23.0.0",
    "ruff>=0.0.270",
]

[build-system]
requires = ["setuptools>=61.0"]
build-backend = "setuptools.build_meta"

[tool.uv]
dev-dependencies = [
    "jupyter>=1.0.0",
]

[tool.black]
line-length = 100
target-version = ['py39']

[tool.ruff]
line-length = 100
select = ["E", "F", "I"]
```

### 2.2 Run uv sync
```bash
uv sync
```

## Verification
```bash
uv --version             # uv is installed
uv run python -c "import covaris; print('OK')"  # package importable
uv run python -c "import yaml; print('OK')"     # pyyaml available
```
