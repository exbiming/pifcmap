from __future__ import annotations

import hashlib
import json
import platform
import sys
from importlib import metadata
from pathlib import Path


REFERENCE_INSTALL_RECEIPT = ".pifcmap_install_receipt.json"
RUNTIME_DISTRIBUTIONS = [
    "numpy",
    "pandas",
    "scipy",
    "numba",
    "localcider",
    "joblib",
    "scikit-learn",
    "matplotlib",
    "biopython",
]


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sha256_text(value: str) -> str:
    return hashlib.sha256(value.encode("utf-8")).hexdigest()


def runtime_provenance() -> dict[str, object]:
    versions: dict[str, str | None] = {}
    for distribution in RUNTIME_DISTRIBUTIONS:
        try:
            versions[distribution] = metadata.version(distribution)
        except metadata.PackageNotFoundError:
            versions[distribution] = None
    return {
        "python_version": platform.python_version(),
        "python_implementation": platform.python_implementation(),
        "python_executable": str(Path(sys.executable).resolve()),
        "platform": platform.platform(),
        "machine": platform.machine(),
        "dependency_versions": versions,
    }


def reference_provenance(reference_dir: Path) -> dict[str, object]:
    reference_dir = reference_dir.expanduser().resolve()
    manifest_path = reference_dir / "stage09_reference_manifest.tsv"
    receipt_path = reference_dir / REFERENCE_INSTALL_RECEIPT
    receipt: dict[str, object] = {}
    if receipt_path.is_file():
        try:
            loaded = json.loads(receipt_path.read_text(encoding="utf-8"))
            if isinstance(loaded, dict):
                receipt = loaded
        except (OSError, json.JSONDecodeError):
            receipt = {"receipt_status": "unreadable"}
    return {
        "reference_name": reference_dir.name,
        "reference_dir": str(reference_dir),
        "reference_manifest_sha256": sha256_file(manifest_path),
        "reference_archive_sha256": receipt.get("archive_sha256"),
        "reference_install_receipt": str(receipt_path) if receipt_path.is_file() else None,
        "reference_install_source": receipt.get("source"),
    }
