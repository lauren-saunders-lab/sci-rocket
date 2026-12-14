from __future__ import annotations

from pathlib import Path

DEFAULT_FEATURE_FALLBACK = [
    "GeneFull_Ex50pAS",
    "GeneFull_ExonOverIntron",
    "GeneFull",
    "Gene",
]


def parse_feature_list(features) -> list[str]:
    """
    Parse feature tokens that may be whitespace and/or comma separated.
    """

    if not features:
        return []

    if isinstance(features, str):
        values = [features]
    else:
        values = list(features)

    parsed: list[str] = []
    for value in values:
        for token in str(value).replace(",", " ").split():
            token = token.strip()
            if token and token not in parsed:
                parsed.append(token)

    return parsed


def build_feature_preference(
    preferred_features=None,
    discovered_features=None,
) -> list[str]:
    """
    Build feature search order from configured preference, defaults and discovery.
    """

    candidate_features: list[str] = []
    for feature in parse_feature_list(preferred_features):
        if feature not in candidate_features:
            candidate_features.append(feature)

    for feature in DEFAULT_FEATURE_FALLBACK:
        if feature not in candidate_features:
            candidate_features.append(feature)

    if discovered_features:
        for feature in discovered_features:
            if feature and feature not in candidate_features:
                candidate_features.append(feature)

    return candidate_features


def find_solo_dir(path_star, sample: str, species: str | None = None) -> Path:
    """
    Find the STARSolo output directory ({sample}_{species}_Solo.out) of one sample.

    A plain "{sample}_*_Solo.out" glob also matches samples that share the prefix
    (e.g. "S1" matches "S1_SP1_medaka_Solo.out"). With a known species the name is
    matched exactly; otherwise the shortest {species} part wins, which is always the
    sample's own directory because a longer sample name adds text to that part.
    """

    path_star = Path(path_star)
    if species:
        solo_dir = path_star / f"{sample}_{species}_Solo.out"
        if not solo_dir.is_dir():
            raise FileNotFoundError(
                f"No STARSolo output directory {solo_dir.name} for sample '{sample}' in {path_star}"
            )
        return solo_dir

    prefix, suffix = f"{sample}_", "_Solo.out"
    solo_dirs = [d for d in path_star.glob(f"{prefix}*{suffix}") if d.is_dir()]
    if not solo_dirs:
        raise FileNotFoundError(
            f"No STARSolo output directory found for sample '{sample}' in {path_star}"
        )

    def species_part(d):
        return d.name[len(prefix):-len(suffix)]

    shortest = min(len(species_part(d)) for d in solo_dirs)
    best = sorted(d for d in solo_dirs if len(species_part(d)) == shortest)
    if len(best) > 1:
        raise ValueError(
            f"Ambiguous STARSolo output directories for sample '{sample}' in {path_star}: "
            f"{[d.name for d in best]}"
        )
    return best[0]


def resolve_solo_feature_paths(
    path_star,
    sample: str,
    preferred_features=None,
    require_filtered_matrix: bool = False,
    species: str | None = None,
):
    """
    Resolve STARSolo feature-specific paths for one sample with feature fallback.
    """

    solo_dir = find_solo_dir(path_star, sample, species=species)
    discovered_features = sorted(
        summary.parent.name for summary in solo_dir.glob("*/Summary.csv")
    )
    candidate_features = build_feature_preference(
        preferred_features=preferred_features,
        discovered_features=discovered_features,
    )

    for feature in candidate_features:
        feature_dir = solo_dir / feature
        summary = feature_dir / "Summary.csv"
        cellreads = feature_dir / "CellReads.stats"
        filtered_dir = feature_dir / "filtered"
        filtered_barcodes = filtered_dir / "barcodes.tsv"
        filtered_features = filtered_dir / "features.tsv"
        filtered_matrix = filtered_dir / "matrix.mtx"
        filtered_barcodes_converted = filtered_dir / "barcodes_converted.tsv"

        required = [summary, cellreads, filtered_barcodes]
        if require_filtered_matrix:
            required.extend([filtered_features, filtered_matrix])

        if all(path.exists() for path in required):
            return {
                "feature": feature,
                "solo_dir": solo_dir,
                "feature_dir": feature_dir,
                "summary": summary,
                "cellreads": cellreads,
                "filtered_dir": filtered_dir,
                "filtered_barcodes": filtered_barcodes,
                "filtered_features": filtered_features,
                "filtered_matrix": filtered_matrix,
                "filtered_barcodes_converted": filtered_barcodes_converted,
            }

    missing = (
        "Summary.csv, CellReads.stats, filtered/barcodes.tsv, filtered/features.tsv and filtered/matrix.mtx"
        if require_filtered_matrix
        else "Summary.csv, CellReads.stats and filtered/barcodes.tsv"
    )
    raise FileNotFoundError(
        f"Could not resolve STARSolo {missing} for sample '{sample}' in {solo_dir} "
        f"using feature order {candidate_features}"
    )
