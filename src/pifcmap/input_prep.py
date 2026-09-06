from __future__ import annotations

import gzip
import re
from dataclasses import dataclass
from pathlib import Path

from .provenance import sha256_file, sha256_text
from .reference import UserInputError


VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")
FASTA_EXTENSIONS = {".fa", ".faa", ".fasta", ".fsa", ".fas", ".gz"}
OUTPUT_PREFIX_PATTERN = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,127}\Z")
RESERVED_OUTPUT_PREFIXES = {"per_query", "stage09", "stage09_user"}


@dataclass(frozen=True)
class PreparedInput:
    fasta_path: Path
    source_kind: str
    record_count: int
    source_sha256: str
    validated_fasta_sha256: str


def _open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open("r")


def _format_error(path: Path, line_no: int, message: str, record_id: str | None = None) -> UserInputError:
    suffix = f" Record: {record_id}." if record_id else ""
    return UserInputError(f"Invalid FASTA input {path} at line {line_no}: {message}.{suffix}")


def _wrap_sequence(seq: str, width: int = 80) -> list[str]:
    return [seq[idx : idx + width] for idx in range(0, len(seq), width)]


def write_fasta(path: Path, rows: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for seq_id, seq in rows:
            handle.write(f">{seq_id}\n")
            for chunk in _wrap_sequence(seq):
                handle.write(f"{chunk}\n")


def _validate_sequence_line(path: Path, line_no: int, line: str, record_id: str) -> str:
    seq = "".join(line.split()).upper()
    if not seq:
        return ""
    bad = sorted({char for char in seq if char not in VALID_AA})
    if bad:
        raise _format_error(path, line_no, f"unsupported amino-acid character(s): {', '.join(bad)}", record_id)
    return seq


def read_and_validate_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    current_id: str | None = None
    current_start = 0
    chunks: list[str] = []
    seen_header = False
    seen_ids: set[str] = set()
    last_line_no = 0

    try:
        handle_context = _open_text(path)
    except OSError as exc:
        raise UserInputError(f"Input FASTA file cannot be opened: {path}") from exc

    with handle_context as handle:
        for line_no, raw_line in enumerate(handle, start=1):
            last_line_no = line_no
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                seen_header = True
                if current_id is not None:
                    if not chunks:
                        raise _format_error(path, current_start, "record has no sequence", current_id)
                    records.append((current_id, "".join(chunks)))
                header = line[1:].strip()
                if not header:
                    raise _format_error(path, line_no, "header is empty")
                current_id = header.split()[0]
                if current_id in seen_ids:
                    raise _format_error(path, line_no, "duplicate record identifier", current_id)
                seen_ids.add(current_id)
                current_start = line_no
                chunks = []
                continue
            if not seen_header or current_id is None:
                raise _format_error(path, line_no, "sequence data appears before the first FASTA header")
            seq = _validate_sequence_line(path, line_no, line, current_id)
            if seq:
                chunks.append(seq)

    if current_id is not None:
        if not chunks:
            raise _format_error(path, current_start, "record has no sequence", current_id)
        records.append((current_id, "".join(chunks)))

    if not records:
        line_no = last_line_no if last_line_no else 1
        raise _format_error(path, line_no, "no FASTA records found")
    return records


def _looks_like_missing_path(raw: str) -> bool:
    path = Path(raw)
    if "/" in raw or "\\" in raw:
        return True
    if path.suffix.lower() in FASTA_EXTENSIONS:
        return True
    if "." in raw:
        return True
    return False


def _normalize_raw_sequence(raw: str) -> str:
    return "".join(raw.split()).upper()


def validate_output_prefix(raw_prefix: str) -> str:
    prefix = str(raw_prefix or "").strip()
    if not OUTPUT_PREFIX_PATTERN.fullmatch(prefix):
        raise UserInputError(
            "--prefix must be a single safe filename component (1-128 characters; "
            "letters, digits, '.', '_', and '-' only; first character must be alphanumeric)."
        )
    if prefix in RESERVED_OUTPUT_PREFIXES:
        raise UserInputError(
            f"--prefix '{prefix}' is reserved because it would overwrite an internal pIFCmap output."
        )
    return prefix


def prepare_input_fasta(raw_input: str, output_dir: Path) -> PreparedInput:
    if not raw_input or not str(raw_input).strip():
        raise UserInputError("Input is required. Use -i/--input.")

    candidate = Path(raw_input).expanduser()
    prep_dir = output_dir / "pifcmap_input"
    if candidate.exists():
        if not candidate.is_file():
            raise UserInputError(f"Input path is not a file: {candidate}")
        rows = read_and_validate_fasta(candidate)
        out_path = prep_dir / "validated_input.fasta"
        write_fasta(out_path, rows)
        return PreparedInput(
            fasta_path=out_path.resolve(),
            source_kind="fasta_file",
            record_count=len(rows),
            source_sha256=sha256_file(candidate),
            validated_fasta_sha256=sha256_file(out_path),
        )

    if _looks_like_missing_path(str(raw_input)):
        raise UserInputError(f"Input FASTA file not found: {raw_input}")

    seq = _normalize_raw_sequence(str(raw_input))
    if not seq:
        raise UserInputError("Input sequence is empty.")
    bad = sorted({char for char in seq if char not in VALID_AA})
    if bad:
        raise UserInputError(f"Input is neither an existing FASTA file nor a valid single protein sequence. Unsupported character(s): {', '.join(bad)}")

    out_path = prep_dir / "query_from_sequence.fasta"
    write_fasta(out_path, [("query_1", seq)])
    return PreparedInput(
        fasta_path=out_path.resolve(),
        source_kind="raw_sequence",
        record_count=1,
        source_sha256=sha256_text(seq),
        validated_fasta_sha256=sha256_file(out_path),
    )
