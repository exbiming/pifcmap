from __future__ import annotations

import csv
import hashlib
import os
import shutil
import subprocess
import tarfile
import tempfile
from pathlib import Path
from urllib.request import urlopen

from .config import (
    DEFAULT_REFERENCE_ARCHIVE,
    DEFAULT_REFERENCE_CHECKSUM,
    DEFAULT_REFERENCE_PRESET,
    DEFAULT_REFERENCE_RELEASE_TAG,
    DEFAULT_REFERENCE_REPO,
    DEFAULT_REFERENCE_ROOT,
    REFERENCE_DOWNLOAD_BASE_URL_ENV,
)
from .io import load_species_alias_map, normalize_token


class PIFCMapError(RuntimeError):
    exit_code = 1


class UserInputError(PIFCMapError):
    exit_code = 2


class ReferenceError(PIFCMapError):
    exit_code = 3


class ExternalDependencyError(PIFCMapError):
    exit_code = 4


REFERENCE_REQUIRED_FILES = [
    "stage09_reference_manifest.tsv",
    "cluster_score_calibrator_isotonic.tsv",
    "stage09_cluster_logistic_numeric_model.tsv",
    "cluster_calibration_quantiles.tsv",
    "pifc_member_clusters.tsv",
    "pifc_family_centroids.tsv",
    "pifc_family_calibration.tsv",
    "pifc_family_member_distances.tsv",
    "pifc_logistic_l2_balanced_model.tsv",
    "pifc_pooled_acceptance_model.tsv",
]

MANIFEST_PATH_COLUMNS = [
    "centroid_path",
    "prior_path",
    "stage6_assignment_path",
    "stage6_mapping_qc_path",
    "stage6_cluster_summary_path",
    "stage7_dir",
]


def _validate_reference_preset_name(name_norm: str) -> None:
    if not name_norm:
        raise UserInputError("Reference name cannot be empty")
    if "\\" in name_norm or "/" in name_norm:
        raise UserInputError("Reference name must be a single preset name, not a path")
    name_path = Path(name_norm)
    if name_path.is_absolute() or len(name_path.parts) != 1 or name_norm in {".", ".."}:
        raise UserInputError("Reference name must stay inside the pIFCmap reference registry")


def _is_default_reference_request(reference: str | None) -> bool:
    return not reference or normalize_token(reference) == DEFAULT_REFERENCE_PRESET


def resolve_reference(reference: str | None, *, auto_install_default: bool = False) -> Path:
    if reference:
        candidate = Path(reference).expanduser()
        if candidate.exists():
            return candidate.resolve()
        preset_candidate = DEFAULT_REFERENCE_ROOT / reference
        if preset_candidate.exists():
            return preset_candidate.resolve()
        if auto_install_default and _is_default_reference_request(reference):
            return install_reference(DEFAULT_REFERENCE_PRESET)
        raise ReferenceError(
            f"Reference not found: {reference}. Provide an existing path or install preset "
            f"{DEFAULT_REFERENCE_PRESET} under {DEFAULT_REFERENCE_ROOT}."
        )

    preset_dir = DEFAULT_REFERENCE_ROOT / DEFAULT_REFERENCE_PRESET
    if preset_dir.exists():
        return preset_dir.resolve()
    if auto_install_default:
        return install_reference(DEFAULT_REFERENCE_PRESET)

    raise ReferenceError(
        "No reference specified and default preset is not installed. "
        f"Expected: {preset_dir}"
    )


def _read_manifest_rows(reference_dir: Path) -> list[dict[str, str]]:
    manifest_path = reference_dir / "stage09_reference_manifest.tsv"
    if not manifest_path.exists():
        return []
    with manifest_path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def check_reference_dir(reference_dir: Path, *, strict_external_paths: bool = True) -> dict[str, object]:
    reference_dir = reference_dir.expanduser().resolve()
    missing = [name for name in REFERENCE_REQUIRED_FILES if not (reference_dir / name).exists()]
    if missing:
        raise ReferenceError(
            f"Reference directory is incomplete: {reference_dir}. Missing files: {', '.join(missing)}"
        )
    rows = _read_manifest_rows(reference_dir)
    missing_columns = sorted({col for col in MANIFEST_PATH_COLUMNS if rows and col not in rows[0]})
    if missing_columns:
        raise ReferenceError(
            f"Reference manifest is incomplete: {reference_dir / 'stage09_reference_manifest.tsv'}. "
            f"Missing columns: {', '.join(missing_columns)}"
        )

    missing_external: list[str] = []
    absolute_external_n = 0
    for row in rows:
        for col in MANIFEST_PATH_COLUMNS:
            raw = str(row.get(col, "")).strip()
            if not raw:
                continue
            raw_path = Path(raw).expanduser()
            if raw_path.is_absolute():
                absolute_external_n += 1
                path = raw_path
            else:
                path = reference_dir / raw_path
            if not path.exists():
                missing_external.append(f"{row.get('species', '?')}:{col}={raw}")

    calibration_dir = reference_dir / "calibration_raw"
    calibration_file_n = len(list(calibration_dir.glob("*_assignment_calibration.tsv.gz"))) if calibration_dir.exists() else 0
    expected_calibration_n = len(rows)
    if calibration_file_n < expected_calibration_n:
        missing_external.append(
            f"calibration_raw expected_at_least={expected_calibration_n} observed={calibration_file_n}"
        )

    if strict_external_paths and missing_external:
        preview = "; ".join(missing_external[:8])
        more = "" if len(missing_external) <= 8 else f"; ... {len(missing_external) - 8} more"
        raise ReferenceError(f"Reference external dependencies are missing: {preview}{more}")

    return {
        "reference_dir": str(reference_dir),
        "required_file_n": len(REFERENCE_REQUIRED_FILES),
        "manifest_species_n": len(rows),
        "absolute_manifest_path_n": absolute_external_n,
        "missing_external_n": len(missing_external),
        "calibration_raw_file_n": calibration_file_n,
    }


def validate_reference_dir(reference_dir: Path) -> None:
    check_reference_dir(reference_dir, strict_external_paths=True)


def list_references(root: Path | None = None) -> list[dict[str, str]]:
    root = (root or DEFAULT_REFERENCE_ROOT).expanduser()
    if not root.exists():
        return []
    rows: list[dict[str, str]] = []
    for entry in sorted(root.iterdir(), key=lambda path: path.name):
        if not entry.exists():
            status = "broken"
        else:
            try:
                summary = check_reference_dir(entry, strict_external_paths=False)
                status = "ok" if int(summary["missing_external_n"]) == 0 else "external-missing"
            except ReferenceError:
                status = "invalid"
        rows.append({"name": entry.name, "path": str(entry.resolve() if entry.exists() else entry), "status": status})
    return rows


def register_reference(name: str, source: str, *, copy: bool = False, force: bool = False, root: Path | None = None) -> Path:
    root = (root or DEFAULT_REFERENCE_ROOT).expanduser()
    source_path = Path(source).expanduser().resolve()
    if not source_path.exists() or not source_path.is_dir():
        raise ReferenceError(f"Reference source is not an existing directory: {source}")
    check_reference_dir(source_path, strict_external_paths=False)

    name_norm = normalize_token(name)
    _validate_reference_preset_name(name_norm)
    root.mkdir(parents=True, exist_ok=True)
    root = root.resolve()
    target = root / name_norm
    if not target.resolve(strict=False).is_relative_to(root):
        raise UserInputError("Reference name must stay inside the pIFCmap reference registry")

    if target.exists() or target.is_symlink():
        if not force:
            raise ReferenceError(f"Reference preset already exists: {target}. Use --force to replace it.")
        if target.is_symlink() or target.is_file():
            target.unlink()
        else:
            shutil.rmtree(target)

    if copy:
        shutil.copytree(source_path, target, symlinks=True)
    else:
        target.symlink_to(source_path, target_is_directory=True)
    return target


def _download_file(url: str, destination: Path) -> None:
    try:
        with urlopen(url) as response, destination.open("wb") as handle:  # noqa: S310
            shutil.copyfileobj(response, handle)
    except OSError as exc:
        raise ExternalDependencyError(f"Could not download reference asset: {url}") from exc


def download_reference_assets(download_dir: Path) -> tuple[Path, Path]:
    download_dir.mkdir(parents=True, exist_ok=True)
    archive_path = download_dir / DEFAULT_REFERENCE_ARCHIVE
    checksum_path = download_dir / DEFAULT_REFERENCE_CHECKSUM
    base_url = os.environ.get(REFERENCE_DOWNLOAD_BASE_URL_ENV, "").strip().rstrip("/")
    if base_url:
        _download_file(f"{base_url}/{DEFAULT_REFERENCE_ARCHIVE}", archive_path)
        _download_file(f"{base_url}/{DEFAULT_REFERENCE_CHECKSUM}", checksum_path)
        return archive_path, checksum_path

    gh = shutil.which("gh")
    if gh is None:
        raise ExternalDependencyError(
            "Default reference is not installed and automatic download needs GitHub CLI. "
            f"Install 'gh' and authenticate, or run 'pifcmap ref install {DEFAULT_REFERENCE_PRESET}' "
            f"after setting {REFERENCE_DOWNLOAD_BASE_URL_ENV} to a release asset URL."
        )

    for pattern in (DEFAULT_REFERENCE_ARCHIVE, DEFAULT_REFERENCE_CHECKSUM):
        try:
            subprocess.run(
                [
                    gh,
                    "release",
                    "download",
                    DEFAULT_REFERENCE_RELEASE_TAG,
                    "--repo",
                    DEFAULT_REFERENCE_REPO,
                    "--pattern",
                    pattern,
                    "--dir",
                    str(download_dir),
                    "--clobber",
                ],
                check=True,
                stdin=subprocess.DEVNULL,
            )
        except subprocess.CalledProcessError as exc:
            raise ExternalDependencyError(
                "GitHub Release reference download failed. Confirm 'gh' is authenticated "
                f"and has access to {DEFAULT_REFERENCE_REPO}."
            ) from exc
    return archive_path, checksum_path


def _read_expected_sha256(checksum_path: Path) -> str:
    for token in checksum_path.read_text().split():
        token = token.strip().lower()
        if len(token) == 64 and all(char in "0123456789abcdef" for char in token):
            return token
    raise ReferenceError(f"Could not parse SHA256 checksum file: {checksum_path}")


def verify_sha256(path: Path, checksum_path: Path) -> None:
    expected = _read_expected_sha256(checksum_path)
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    observed = digest.hexdigest()
    if observed != expected:
        raise ReferenceError(f"Reference checksum mismatch for {path.name}: expected {expected}, observed {observed}")


def _safe_extract_tar(archive_path: Path, destination: Path) -> None:
    destination.mkdir(parents=True, exist_ok=True)
    destination_resolved = destination.resolve()
    with tarfile.open(archive_path, "r:gz") as tar:
        for member in tar.getmembers():
            if member.issym() or member.islnk():
                raise ReferenceError(f"Reference archive must not contain links: {member.name}")
            target = (destination / member.name).resolve()
            if not target.is_relative_to(destination_resolved):
                raise ReferenceError(f"Unsafe path in reference archive: {member.name}")
        tar.extractall(destination)  # noqa: S202


def _find_extracted_reference(extract_dir: Path) -> Path:
    candidates = [extract_dir]
    candidates.extend(path for path in extract_dir.iterdir() if path.is_dir())
    for candidate in candidates:
        try:
            check_reference_dir(candidate, strict_external_paths=False)
            return candidate
        except ReferenceError:
            continue
    raise ReferenceError(f"No valid reference directory found after extracting into {extract_dir}")


def install_reference(name: str = DEFAULT_REFERENCE_PRESET, *, force: bool = False, root: Path | None = None) -> Path:
    name_norm = normalize_token(name)
    if name_norm != DEFAULT_REFERENCE_PRESET:
        raise ReferenceError(f"Automatic install is only available for {DEFAULT_REFERENCE_PRESET}, not {name}.")
    _validate_reference_preset_name(name_norm)

    root = (root or DEFAULT_REFERENCE_ROOT).expanduser()
    root.mkdir(parents=True, exist_ok=True)
    root = root.resolve()
    target = root / name_norm
    if not target.resolve(strict=False).is_relative_to(root):
        raise UserInputError("Reference name must stay inside the pIFCmap reference registry")

    if target.exists() or target.is_symlink():
        try:
            check_reference_dir(target, strict_external_paths=True)
            if not force:
                return target.resolve()
        except ReferenceError:
            if not force:
                raise ReferenceError(f"Reference preset exists but is invalid: {target}. Use --force to reinstall.")
        if target.is_symlink() or target.is_file():
            target.unlink()
        else:
            shutil.rmtree(target)

    with tempfile.TemporaryDirectory(prefix="pifcmap_reference_") as tmp:
        tmp_dir = Path(tmp)
        archive_path, checksum_path = download_reference_assets(tmp_dir)
        verify_sha256(archive_path, checksum_path)
        extract_dir = tmp_dir / "extract"
        _safe_extract_tar(archive_path, extract_dir)
        extracted_reference = _find_extracted_reference(extract_dir)
        shutil.move(str(extracted_reference), str(target))
    check_reference_dir(target, strict_external_paths=True)
    return target.resolve()


def normalize_selected_species(raw: str) -> str:
    alias_map = load_species_alias_map()
    tokens = [token.strip() for token in raw.split(",") if token.strip()]
    if not tokens:
        raise UserInputError("--selected-species must include at least one Plant17 species")
    canonical: list[str] = []
    unknown: list[str] = []
    for token in tokens:
        key = normalize_token(token)
        if key not in alias_map:
            unknown.append(token)
            continue
        canonical.append(alias_map[key])
    if unknown:
        raise UserInputError(f"Unknown --selected-species entries: {', '.join(unknown)}")
    deduped: list[str] = []
    for item in canonical:
        if item not in deduped:
            deduped.append(item)
    return ",".join(deduped)
