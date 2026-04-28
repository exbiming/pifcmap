#!/usr/bin/env python3

from __future__ import annotations

import os
from pathlib import Path

import pandas as pd


DEFAULT_PROJECT_ROOT = Path(
    os.environ.get("PIFCMAP_PROJECT_ROOT", str(Path(__file__).resolve().parents[4]))
)
DEFAULT_STAGE08_GRAPH_ROOT = (
    DEFAULT_PROJECT_ROOT
    / "result"
    / "species"
    / "stage8_pan"
    / "graph_community"
)
DEFAULT_STAGE08_COMMUNITIES = (
    DEFAULT_STAGE08_GRAPH_ROOT
    / "formal_2026-04-21_pooled17_v3_keggbase_ties_parallel52"
    / "panel17_final_communities.tsv"
)
DEFAULT_STAGE08_TRAINING_MANIFEST = (
    DEFAULT_STAGE08_GRAPH_ROOT
    / "formal_2026-04-21_pooled17_v3_keggbase_ties_parallel52"
    / "training_manifest.tsv"
)
DEFAULT_STAGE08_PIFC_MAPPING = (
    DEFAULT_STAGE08_GRAPH_ROOT
    / "pifc_evidence_2026-04-21_keggbase_ties_v1"
    / "promoted_pifc_id_mapping.tsv"
)


PANEL17_SPECIES = [
    {
        "species": "arath",
        "chinese_name": "拟南芥",
        "scientific_name": "Arabidopsis thaliana",
        "source_cohort": "group1",
        "stage08_group": "A",
        "broad_clade": "eudicot",
    },
    {
        "species": "osat_jap",
        "chinese_name": "粳稻",
        "scientific_name": "Oryza sativa japonica group",
        "source_cohort": "group1",
        "stage08_group": "A",
        "broad_clade": "monocot",
    },
    {
        "species": "zmays",
        "chinese_name": "玉米",
        "scientific_name": "Zea mays",
        "source_cohort": "group1",
        "stage08_group": "A",
        "broad_clade": "monocot",
    },
    {
        "species": "bdist",
        "chinese_name": "短柄草",
        "scientific_name": "Brachypodium distachyon",
        "source_cohort": "group1",
        "stage08_group": "A",
        "broad_clade": "monocot",
    },
    {
        "species": "mtrunc",
        "chinese_name": "蒺藜苜蓿",
        "scientific_name": "Medicago truncatula",
        "source_cohort": "group1",
        "stage08_group": "A",
        "broad_clade": "eudicot",
    },
    {
        "species": "ppatens",
        "chinese_name": "苔藓",
        "scientific_name": "Physcomitrium patens",
        "source_cohort": "remaining15",
        "stage08_group": "A",
        "broad_clade": "moss",
    },
    {
        "species": "atrich",
        "chinese_name": "无油樟",
        "scientific_name": "Amborella trichopoda",
        "source_cohort": "remaining15",
        "stage08_group": "B",
        "broad_clade": "basal_angiosperm",
    },
    {
        "species": "smoell",
        "chinese_name": "卷柏",
        "scientific_name": "Selaginella moellendorffii",
        "source_cohort": "remaining15",
        "stage08_group": "B",
        "broad_clade": "lycophyte",
    },
    {
        "species": "sbicol",
        "chinese_name": "高粱",
        "scientific_name": "Sorghum bicolor",
        "source_cohort": "remaining15",
        "stage08_group": "B",
        "broad_clade": "monocot",
    },
    {
        "species": "gmax",
        "chinese_name": "大豆",
        "scientific_name": "Glycine max",
        "source_cohort": "remaining15",
        "stage08_group": "B",
        "broad_clade": "eudicot",
    },
    {
        "species": "slyc",
        "chinese_name": "番茄",
        "scientific_name": "Solanum lycopersicum",
        "source_cohort": "remaining15",
        "stage08_group": "B",
        "broad_clade": "eudicot",
    },
    {
        "species": "mpoly",
        "chinese_name": "地钱",
        "scientific_name": "Marchantia polymorpha",
        "source_cohort": "remaining15",
        "stage08_group": "B",
        "broad_clade": "liverwort",
    },
    {
        "species": "bnapus",
        "chinese_name": "甘蓝型油菜",
        "scientific_name": "Brassica napus",
        "source_cohort": "remaining15",
        "stage08_group": "C",
        "broad_clade": "eudicot",
    },
    {
        "species": "hvulg",
        "chinese_name": "大麦",
        "scientific_name": "Hordeum vulgare",
        "source_cohort": "remaining15",
        "stage08_group": "C",
        "broad_clade": "monocot",
    },
    {
        "species": "stub",
        "chinese_name": "马铃薯",
        "scientific_name": "Solanum tuberosum",
        "source_cohort": "remaining15",
        "stage08_group": "C",
        "broad_clade": "eudicot",
    },
    {
        "species": "taes",
        "chinese_name": "小麦",
        "scientific_name": "Triticum aestivum",
        "source_cohort": "remaining15",
        "stage08_group": "C",
        "broad_clade": "monocot",
    },
    {
        "species": "osat_zs97",
        "chinese_name": "籼稻(ZS97)",
        "scientific_name": "Oryza sativa ZS97",
        "source_cohort": "remaining15",
        "stage08_group": "C",
        "broad_clade": "monocot",
    },
]


def load_panel17_metadata(project_root: Path = DEFAULT_PROJECT_ROOT) -> pd.DataFrame:
    manifest_path = (
        project_root
        / "result"
        / "species"
        / "stage8_pan"
        / "graph_community"
        / "formal_2026-04-21_pooled17_v3_keggbase_ties_parallel52"
        / "training_manifest.tsv"
    )
    if manifest_path.exists():
        return pd.read_csv(manifest_path, sep="\t").copy()
    return pd.DataFrame(PANEL17_SPECIES).copy()


def cluster_index_to_label(cluster_index: int) -> str:
    return f"Cluster_{int(cluster_index):02d}"


def cluster_label_to_index(cluster_label: str) -> int:
    return int(str(cluster_label).split("_")[1])


def stage6_dir_for_species(project_root: Path, species: str, source_cohort: str, final_k: int) -> Path:
    return (
        project_root
        / "result"
        / "species"
        / "stage6_map"
        / source_cohort
        / species
        / f"relaxed_70_300_k{final_k}"
    )


def stage7_dir_for_species(project_root: Path, species: str, source_cohort: str, final_k: int) -> Path:
    root_name = f"{source_cohort}_go_kegg_nl35_lk45_2026-04-01"
    return (
        project_root
        / "result"
        / "species"
        / "stage7_enrich"
        / root_name
        / species
        / f"relaxed_70_300_k{final_k}"
        / "nl35_lk45_dmin15"
    )


def stage5_centroid_path_for_species(project_root: Path, species: str, source_cohort: str, final_k: int) -> Path:
    return (
        project_root
        / "result"
        / "species"
        / "stage5_k"
        / source_cohort
        / species
        / "relaxed_70_300"
        / f"k{final_k}"
        / "centroids.tsv"
    )


def stage3_prior_path_for_species(project_root: Path, species: str) -> Path:
    return project_root / "result" / "species" / "stage3_90d" / species / "priors" / "compositional_prior.tsv"


def load_pifc_member_table(project_root: Path) -> pd.DataFrame:
    graph_root = project_root / "result" / "species" / "stage8_pan" / "graph_community"
    mapping_path = graph_root / "pifc_evidence_2026-04-21_keggbase_ties_v1" / "promoted_pifc_id_mapping.tsv"
    communities_path = graph_root / "formal_2026-04-21_pooled17_v3_keggbase_ties_parallel52" / "panel17_final_communities.tsv"
    manifest_path = graph_root / "formal_2026-04-21_pooled17_v3_keggbase_ties_parallel52" / "training_manifest.tsv"

    pifc_map = pd.read_csv(mapping_path, sep="\t")
    communities = pd.read_csv(communities_path, sep="\t")
    manifest = pd.read_csv(manifest_path, sep="\t")
    manifest_lookup = manifest.set_index("species").to_dict(orient="index")

    merged = pifc_map.merge(
        communities[
            [
                "community_id",
                "member_ids",
                "species_balanced_centroid_json",
                "clade_balanced_centroid_json",
            ]
        ],
        on="community_id",
        how="left",
        validate="one_to_one",
    )
    if merged["member_ids"].isna().any():
        missing = merged.loc[merged["member_ids"].isna(), "community_id"].tolist()
        raise ValueError(f"Missing stage08 communities for pIFC IDs: {missing}")

    rows: list[dict[str, object]] = []
    for row in merged.itertuples(index=False):
        for member_id in str(row.member_ids).split(","):
            if not member_id:
                continue
            species, cluster_label = member_id.split("|", 1)
            meta = manifest_lookup[species]
            rows.append(
                {
                    "pifc_id": row.pifc_id,
                    "source_family_id": row.community_id,
                    "source_method": "stage08_graph_community_keggbase_ties",
                    "community_id": row.community_id,
                    "species": species,
                    "scientific_name": meta["scientific_name"],
                    "chinese_name": meta["chinese_name"],
                    "species_cluster_label": member_id,
                    "cluster_label": cluster_label,
                    "pifc_species_balanced_centroid_json": row.species_balanced_centroid_json,
                    "pifc_clade_balanced_centroid_json": row.clade_balanced_centroid_json,
                }
            )
    return pd.DataFrame(rows).drop_duplicates().sort_values(
        ["pifc_id", "species", "species_cluster_label"]
    ).reset_index(drop=True)


def load_final_k_map(project_root: Path) -> dict[str, int]:
    group1_path = project_root / "report" / "decision" / "group1_2026-04-01" / "group1_relaxed_70_300_final_k.tsv"
    remaining_path = (
        project_root
        / "report"
        / "decision"
        / "remaining15_2026-04-01"
        / "remaining15_relaxed_70_300_final_k.tsv"
    )
    group1 = pd.read_csv(group1_path, sep="\t")
    remaining = pd.read_csv(remaining_path, sep="\t")
    merged = pd.concat([group1, remaining], ignore_index=True)
    return dict(zip(merged["species"], merged["final_k_relaxed_70_300"].astype(int)))
