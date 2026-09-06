from __future__ import annotations

import os
from pathlib import Path

from .version import APP_NAME

DEFAULT_REFERENCE_PRESET = "plant17_v2026.04.23"
DEFAULT_REFERENCE_ROOT = Path(os.environ.get("PIFCMAP_REFERENCE_ROOT", "")).expanduser() if os.environ.get("PIFCMAP_REFERENCE_ROOT", "").strip() else Path.home() / ".pifcmap" / "references"
DEFAULT_REFERENCE_RELEASE_TAG = "reference-assets"
DEFAULT_REFERENCE_REPO = "exbiming/pifcmap"
DEFAULT_REFERENCE_ARCHIVE = "pifcmap-reference-plant17-v2026.04.23.tar.gz"
DEFAULT_REFERENCE_CHECKSUM = "pifcmap-reference-plant17-v2026.04.23.tar.gz.sha256"
REFERENCE_DOWNLOAD_BASE_URL_ENV = "PIFCMAP_REFERENCE_DOWNLOAD_BASE_URL"
DEFAULT_OUTPUT_PREFIX = "pifcmap"
DEFAULT_NUM_SCRAMBLES = 100000
DEFAULT_PIFC_CUTOFF = 0.85


def env_path(name: str) -> Path | None:
    raw = os.environ.get(name, "").strip()
    if not raw:
        return None
    return Path(raw).expanduser()


PACKAGE_ROOT = Path(__file__).resolve().parents[2]
RESOURCE_DIR = Path(__file__).resolve().parent / "resources"

__all__ = [
    "APP_NAME",
    "DEFAULT_REFERENCE_ARCHIVE",
    "DEFAULT_REFERENCE_CHECKSUM",
    "DEFAULT_REFERENCE_PRESET",
    "DEFAULT_REFERENCE_RELEASE_TAG",
    "DEFAULT_REFERENCE_REPO",
    "DEFAULT_REFERENCE_ROOT",
    "DEFAULT_OUTPUT_PREFIX",
    "DEFAULT_NUM_SCRAMBLES",
    "DEFAULT_PIFC_CUTOFF",
    "PACKAGE_ROOT",
    "REFERENCE_DOWNLOAD_BASE_URL_ENV",
    "RESOURCE_DIR",
    "env_path",
]
