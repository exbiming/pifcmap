from __future__ import annotations

import os
from pathlib import Path

from .version import APP_NAME

DEFAULT_REFERENCE_PRESET = "plant17_v2026.04.23"
DEFAULT_REFERENCE_ROOT = Path(os.environ.get("PIFCMAP_REFERENCE_ROOT", "")).expanduser() if os.environ.get("PIFCMAP_REFERENCE_ROOT", "").strip() else Path.home() / ".pifcmap" / "references"
DEFAULT_OUTPUT_PREFIX = "pifcmap"


def env_path(name: str) -> Path | None:
    raw = os.environ.get(name, "").strip()
    if not raw:
        return None
    return Path(raw).expanduser()


PACKAGE_ROOT = Path(__file__).resolve().parents[2]
RESOURCE_DIR = Path(__file__).resolve().parent / "resources"

__all__ = [
    "APP_NAME",
    "DEFAULT_REFERENCE_PRESET",
    "DEFAULT_REFERENCE_ROOT",
    "DEFAULT_OUTPUT_PREFIX",
    "PACKAGE_ROOT",
    "RESOURCE_DIR",
    "env_path",
]
