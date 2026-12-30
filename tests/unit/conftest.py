"""
conftest.py — Chargement de bin/phylo_report.py pour les tests unitaires.
================================================================================
    POURQUOI un chargement par chemin : bin/phylo_report.py est un script
    exécutable appelé par Nextflow, pas un paquet installable. On le charge
    donc par son chemin plutôt que par un `import` classique, ce qui évite
    d'ajouter un setup.py ou un __init__.py au seul usage des tests.
"""

import importlib.util
import pathlib
import sys

import pytest

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
SCRIPT = REPO_ROOT / "bin" / "phylo_report.py"


@pytest.fixture(scope="session")
def phylo():
    """Le module bin/phylo_report.py, chargé une fois pour toute la session."""
    spec = importlib.util.spec_from_file_location("phylo_report", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    sys.modules["phylo_report"] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def write(tmp_path):
    """Écrit un fichier de test et retourne son chemin."""
    def _write(name, content):
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content)
        return path
    return _write
