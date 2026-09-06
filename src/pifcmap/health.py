from __future__ import annotations

import importlib
import os
import tempfile
from pathlib import Path


REQUIRED_IMPORTS = [
    ("numpy", "numpy"),
    ("pandas", "pandas"),
    ("scipy", "scipy"),
    ("numba", "numba"),
    ("sklearn", "scikit-learn"),
    ("joblib", "joblib"),
    ("matplotlib", "matplotlib"),
    ("Bio", "biopython"),
    ("localcider", "localcider"),
    ("mobidb_lite", "bundled mobidb_lite"),
]


def _ensure_mplconfigdir() -> None:
    if os.environ.get("MPLCONFIGDIR", "").strip():
        return
    config_dir = Path(tempfile.gettempdir()) / f"pifcmap_mplconfig_{os.environ.get('USER', 'user')}"
    config_dir.mkdir(parents=True, exist_ok=True)
    os.environ["MPLCONFIGDIR"] = str(config_dir)


def check_runtime_dependencies() -> list[str]:
    _ensure_mplconfigdir()
    errors: list[str] = []
    for module_name, label in REQUIRED_IMPORTS:
        try:
            importlib.import_module(module_name)
        except Exception as exc:  # noqa: BLE001
            errors.append(f"{label} ({module_name}): {exc.__class__.__name__}: {exc}")
    return errors
