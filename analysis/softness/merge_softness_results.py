from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path.cwd()
SOURCES = [
    ("cluster_mzy", ROOT / "cluster_mzy"),
    ("cluster_nsgm", ROOT / "cluster_nsgm"),
]
OUT_DIR = ROOT / "merged_T973_d2min_dr0p1_rc12_fullLi"


def load_source(cluster: str, directory: Path):
    xs = []
    metas = []
    feature_ref = None
    stats = []

    for npz_path in sorted(directory.glob("*.npz")):
        prefix = npz_path.with_suffix("")
        meta_path = prefix.with_suffix(".meta.csv")
        features_path = prefix.with_suffix(".features.json")
        summary_path = prefix.with_suffix(".summary.json")

        if not meta_path.exists():
            raise FileNotFoundError(f"Missing meta file for {npz_path}")
        if not features_path.exists():
            raise FileNotFoundError(f"Missing feature file for {npz_path}")

        features = json.loads(features_path.read_text(encoding="utf-8"))
        if feature_ref is None:
            feature_ref = features
        elif features != feature_ref:
            raise ValueError(f"Feature mismatch in {features_path}")

        x = np.load(npz_path)["X"]
        meta = pd.read_csv(meta_path)
        if len(meta) != x.shape[0]:
            raise ValueError(f"Row mismatch: {npz_path} has {x.shape[0]}, meta has {len(meta)}")

        meta["source_cluster"] = cluster
        meta["source_part"] = npz_path.name
        xs.append(x.astype(np.float32, copy=False))
        metas.append(meta)

        row = {
            "source_cluster": cluster,
            "part": npz_path.name,
            "rows": int(x.shape[0]),
            "features": int(x.shape[1]),
        }
        if summary_path.exists():
            summary = json.loads(summary_path.read_text(encoding="utf-8"))
            row["valid_dirs"] = summary.get("valid_dirs")
            row["failed_count"] = len(summary.get("failed", []))
        stats.append(row)

    if not xs:
        raise SystemExit(f"No npz files found in {directory}")

    return xs, metas, feature_ref, stats


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    all_xs = []
    all_metas = []
    all_stats = []
    feature_ref = None

    for cluster, directory in SOURCES:
        xs, metas, features, stats = load_source(cluster, directory)
        if feature_ref is None:
            feature_ref = features
        elif features != feature_ref:
            raise ValueError(f"Feature mismatch between sources at {directory}")
        all_xs.extend(xs)
        all_metas.extend(metas)
        all_stats.extend(stats)

    x_all = np.vstack(all_xs).astype(np.float32, copy=False)
    meta_all = pd.concat(all_metas, ignore_index=True)

    before_rows = len(meta_all)
    duplicate_mask = meta_all.duplicated(
        subset=["global_idx", "temperature_K", "li_id"],
        keep="first",
    )
    keep = ~duplicate_mask.to_numpy()
    duplicate_rows = int(duplicate_mask.sum())

    x_all = x_all[keep]
    meta_all = meta_all.loc[keep].reset_index(drop=True)

    order = np.lexsort(
        (
            meta_all["li_id"].to_numpy(),
            meta_all["temperature_K"].to_numpy(),
            meta_all["global_idx"].to_numpy(),
        )
    )
    x_all = x_all[order]
    meta_all = meta_all.iloc[order].reset_index(drop=True)
    meta_all["merged_row"] = np.arange(len(meta_all), dtype=np.int64)

    np.savez_compressed(OUT_DIR / "softness_all_T973_dr0p1_rc12_fullLi.npz", X=x_all)
    meta_all.to_csv(OUT_DIR / "softness_all_T973_dr0p1_rc12_fullLi.meta.csv", index=False)
    (OUT_DIR / "softness_all_T973_dr0p1_rc12_fullLi.features.json").write_text(
        json.dumps(feature_ref, indent=2),
        encoding="utf-8",
    )

    stats_df = pd.DataFrame(all_stats)
    stats_df.to_csv(OUT_DIR / "merge_part_stats.csv", index=False)

    summary = {
        "sources": [{"name": name, "directory": str(path)} for name, path in SOURCES],
        "before_dedup_rows": int(before_rows),
        "duplicate_rows_removed": duplicate_rows,
        "merged_rows": int(x_all.shape[0]),
        "num_features": int(x_all.shape[1]),
        "num_parts": int(len(all_stats)),
        "global_idx_min": int(meta_all["global_idx"].min()),
        "global_idx_max": int(meta_all["global_idx"].max()),
        "unique_global_idx": int(meta_all["global_idx"].nunique()),
        "clusters": meta_all["source_cluster"].value_counts().to_dict(),
    }
    (OUT_DIR / "merge_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
