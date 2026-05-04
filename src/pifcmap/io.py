from __future__ import annotations

import csv
import re
from pathlib import Path

from .config import RESOURCE_DIR


def normalize_token(value: str) -> str:
    token = value.strip().lower().replace("（", "(").replace("）", ")")
    token = re.sub(r"\s*/\s*", "/", token)
    token = re.sub(r"[\s\-]+", "_", token)
    token = re.sub(r"_+", "_", token)
    token = token.replace("_(", "(").replace(")_", ")")
    return token


def load_species_alias_rows() -> list[dict[str, str]]:
    path = RESOURCE_DIR / "species_aliases.tsv"
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load_species_alias_map() -> dict[str, str]:
    rows = load_species_alias_rows()
    mapping: dict[str, str] = {}
    for row in rows:
        canonical = normalize_token(row["canonical_code"])
        aliases = [row["canonical_code"], row["scientific_name"], row["uniprot_code"]]
        for alias in aliases:
            alias_norm = normalize_token(alias)
            if alias_norm:
                mapping[alias_norm] = canonical
    return mapping


def load_species_uniprot_codes() -> list[str]:
    codes: list[str] = []
    for row in load_species_alias_rows():
        code = row["uniprot_code"].strip().upper()
        if code and code not in codes:
            codes.append(code)
    return codes
