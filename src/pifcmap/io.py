from __future__ import annotations

import csv
import re
from pathlib import Path

from .config import RESOURCE_DIR


def normalize_token(value: str) -> str:
    token = value.strip().lower()
    token = re.sub(r"[\s\-]+", "_", token)
    token = re.sub(r"_+", "_", token)
    return token


def load_species_alias_map() -> dict[str, str]:
    path = RESOURCE_DIR / "species_aliases.tsv"
    mapping: dict[str, str] = {}
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            canonical = normalize_token(row["canonical_code"])
            aliases = [row["canonical_code"], row["scientific_name"], row["uniprot_code"]]
            extra = row.get("extra_aliases", "")
            if extra:
                aliases.extend(extra.split(";"))
            for alias in aliases:
                alias_norm = normalize_token(alias)
                if alias_norm:
                    mapping[alias_norm] = canonical
    return mapping
