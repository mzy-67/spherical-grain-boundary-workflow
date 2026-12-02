#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from pathlib import Path
import json
import time
import os

import numpy as np
import pandas as pd

from sklearn.model_selection import GroupShuffleSplit
from sklearn.preprocessing import StandardScaler
from sklearn.svm import LinearSVC
from sklearn.metrics import accuracy_score, balanced_accuracy_score, confusion_matrix


# ============================================================
# 0. Paths and settings
# ============================================================

BASE = Path(os.environ.get("SOFTNESS_DATA", "merged_T973_d2min_dr0p1_rc12_fullLi"))
OUTDIR = BASE / "svm"
OUTDIR.mkdir(parents=True, exist_ok=True)

META_CSV = BASE / "softness_all_T973_dr0p1_rc12_fullLi.meta.csv"
FEATURE_NPZ = BASE / "softness_all_T973_dr0p1_rc12_fullLi.npz"
FEATURE_JSON = BASE / "softness_all_T973_dr0p1_rc12_fullLi.features.json"

R_MAX = 30.0
Z_MAX = 10.0
EXTREME_FRAC = 0.15
RCUTOFF = 12.0

RANDOM_STATE = 42
TEST_SIZE = 0.20
C_VALUE = 1.0
MAX_ITER = 5000
PREDICT_CHUNK_SIZE = 200_000


# ============================================================
# 1. Helpers
# ============================================================

def parse_feature_r(name):
    # Example: G_Li-O_r10.20
    try:
        return float(str(name).rsplit("_r", 1)[1])
    except Exception:
        return np.nan


def load_feature_names(path):
    with open(path, "r", encoding="utf-8") as f:
        obj = json.load(f)

    if isinstance(obj, dict):
        names = obj.get("feature_names") or obj.get("features") or obj.get("columns")
    else:
        names = obj

    if names is None:
        raise ValueError(f"Cannot find feature names in {path}")

    return [str(x) for x in names]


def select_feature_columns(feature_names):
    keep = []
    keep_names = []

    for i, name in enumerate(feature_names):
        r = parse_feature_r(name)
        is_lili = "Li-Li" in name
        if (not is_lili) and np.isfinite(r) and r <= RCUTOFF + 1e-8:
            keep.append(i)
            keep_names.append(name)

    if len(keep) == 0:
        raise ValueError("No features kept after removing Li-Li and applying Rcutoff.")

    return np.array(keep, dtype=int), keep_names


def make_labels(core):
    dcum = core["Dcum_D2min_A"].to_numpy(float)
    msd = core["MSD_A2"].to_numpy(float)

    dcum_low = np.quantile(dcum, EXTREME_FRAC)
    dcum_high = np.quantile(dcum, 1.0 - EXTREME_FRAC)
    msd_low = np.quantile(msd, EXTREME_FRAC)
    msd_high = np.quantile(msd, 1.0 - EXTREME_FRAC)

    labels = np.full(len(core), -1, dtype=np.int8)

    immobile = (dcum <= dcum_low) & (msd <= msd_low)
    mobile = (dcum >= dcum_high) & (msd >= msd_high)

    labels[immobile] = 0
    labels[mobile] = 1

    thresholds = {
        "extreme_frac": EXTREME_FRAC,
        "dcum_low": float(dcum_low),
        "dcum_high": float(dcum_high),
        "msd_low": float(msd_low),
        "msd_high": float(msd_high),
        "n_core": int(len(core)),
        "n_immobile": int(np.sum(immobile)),
        "n_mobile": int(np.sum(mobile)),
        "n_middle": int(np.sum(labels < 0)),
    }

    return labels, thresholds


def metric_row(split, y_true, y_pred):
    cm = confusion_matrix(y_true, y_pred, labels=[0, 1])
    immobile_acc = cm[0, 0] / cm[0].sum() if cm[0].sum() else np.nan
    mobile_acc = cm[1, 1] / cm[1].sum() if cm[1].sum() else np.nan

    return {
        "split": split,
        "n": int(len(y_true)),
        "accuracy": float(accuracy_score(y_true, y_pred)),
        "balanced_accuracy": float(balanced_accuracy_score(y_true, y_pred)),
        "immobile_count": int(np.sum(y_true == 0)),
        "mobile_count": int(np.sum(y_true == 1)),
        "immobile_accuracy": float(immobile_acc),
        "mobile_accuracy": float(mobile_acc),
        "tn": int(cm[0, 0]),
        "fp": int(cm[0, 1]),
        "fn": int(cm[1, 0]),
        "tp": int(cm[1, 1]),
    }


def main():
    t0 = time.time()

    print("=" * 80)
    print("Load metadata")
    print("=" * 80)
    meta = pd.read_csv(META_CSV)

    if "MSD_A2" not in meta.columns:
        if "final_disp_A" not in meta.columns:
            raise ValueError("Neither MSD_A2 nor final_disp_A exists.")
        meta["MSD_A2"] = meta["final_disp_A"] ** 2
        print("[info] MSD_A2 not found; computed as final_disp_A ** 2")

    core_mask = (
        (meta["radial0_A"] < R_MAX)
        & (meta["zdist0_A"] < Z_MAX)
        & np.isfinite(meta["Dcum_D2min_A"])
        & np.isfinite(meta["MSD_A2"])
    )
    core = meta.loc[core_mask].copy().reset_index(drop=True)
    core["core_row"] = np.arange(len(core), dtype=int)

    labels, thresholds = make_labels(core)
    core["label"] = labels
    core["label_name"] = np.where(labels == 1, "mobile", np.where(labels == 0, "immobile", "middle"))

    pd.DataFrame([thresholds]).to_csv(OUTDIR / "label_thresholds.csv", index=False)
    core[[
        "core_row", "global_idx", "job_dir", "li_id", "radial0_A", "zdist0_A",
        "Dcum_D2min_A", "MSD_A2", "final_disp_A", "path_length_A",
        "merged_row", "label", "label_name"
    ]].to_csv(OUTDIR / "core_li_labels_Dcum_MSD_top15.csv", index=False)

    print("Core Li:", len(core))
    print("Label thresholds:", thresholds)

    print("=" * 80)
    print("Load feature names and select no-LiLi RDF")
    print("=" * 80)
    feature_names = load_feature_names(FEATURE_JSON)
    feat_cols, feat_names_used = select_feature_columns(feature_names)

    with open(OUTDIR / "feature_names_used_noLiLi_Rcut12.json", "w", encoding="utf-8") as f:
        json.dump(feat_names_used, f, indent=2)

    print("Original n_features:", len(feature_names))
    print("Used n_features:", len(feat_cols))
    print("First used features:", feat_names_used[:10])

    print("=" * 80)
    print("Train/test split by global_idx")
    print("=" * 80)
    labelled_idx = np.where(labels >= 0)[0]
    groups = core.loc[labelled_idx, "global_idx"].to_numpy()
    y = labels[labelled_idx].astype(int)

    splitter = GroupShuffleSplit(n_splits=1, test_size=TEST_SIZE, random_state=RANDOM_STATE)
    train_local, test_local = next(splitter.split(labelled_idx, y, groups=groups))
    train_idx = labelled_idx[train_local]
    test_idx = labelled_idx[test_local]

    core["split"] = "middle"
    core.loc[train_idx, "split"] = "train"
    core.loc[test_idx, "split"] = "test"

    split_summary = pd.DataFrame([
        {"split": "train", "n": int(len(train_idx)), "immobile": int(np.sum(labels[train_idx] == 0)), "mobile": int(np.sum(labels[train_idx] == 1))},
        {"split": "test", "n": int(len(test_idx)), "immobile": int(np.sum(labels[test_idx] == 0)), "mobile": int(np.sum(labels[test_idx] == 1))},
        {"split": "middle", "n": int(np.sum(labels < 0)), "immobile": 0, "mobile": 0},
    ])
    split_summary.to_csv(OUTDIR / "split_summary.csv", index=False)
    print(split_summary.to_string(index=False))

    print("=" * 80)
    print("Load RDF matrix")
    print("=" * 80)
    X_all = np.load(FEATURE_NPZ)["X"]
    print("X shape:", X_all.shape, X_all.dtype)

    train_rows = core.loc[train_idx, "merged_row"].to_numpy(dtype=int)
    test_rows = core.loc[test_idx, "merged_row"].to_numpy(dtype=int)

    X_train = X_all[train_rows][:, feat_cols].astype(np.float32, copy=False)
    X_test = X_all[test_rows][:, feat_cols].astype(np.float32, copy=False)
    y_train = labels[train_idx].astype(int)
    y_test = labels[test_idx].astype(int)

    print("=" * 80)
    print("Scale and train LinearSVC")
    print("=" * 80)
    scaler = StandardScaler()
    X_train_s = scaler.fit_transform(X_train)
    X_test_s = scaler.transform(X_test)

    clf = LinearSVC(
        C=C_VALUE,
        class_weight="balanced",
        dual=False,
        max_iter=MAX_ITER,
        random_state=RANDOM_STATE,
        tol=1e-4,
    )
    clf.fit(X_train_s, y_train)

    pred_train = clf.predict(X_train_s)
    pred_test = clf.predict(X_test_s)

    metrics = pd.DataFrame([
        metric_row("train", y_train, pred_train),
        metric_row("test", y_test, pred_test),
    ])
    metrics["C"] = C_VALUE
    metrics["n_features"] = len(feat_cols)
    metrics["converged"] = bool(clf.n_iter_ < MAX_ITER)
    metrics["n_iter"] = int(clf.n_iter_)
    metrics.to_csv(OUTDIR / "svm_accuracy_metrics.csv", index=False)
    print(metrics.to_string(index=False))

    print("=" * 80)
    print("Score all core Li: softness S = SVM decision_function")
    print("=" * 80)
    n_core = len(core)
    softness = np.empty(n_core, dtype=np.float32)
    pred_all = np.empty(n_core, dtype=np.int8)

    merged_rows_all = core["merged_row"].to_numpy(dtype=int)
    for start in range(0, n_core, PREDICT_CHUNK_SIZE):
        end = min(start + PREDICT_CHUNK_SIZE, n_core)
        rows = merged_rows_all[start:end]
        X_chunk = X_all[rows][:, feat_cols].astype(np.float32, copy=False)
        X_chunk_s = scaler.transform(X_chunk)
        s = clf.decision_function(X_chunk_s)
        p = clf.predict(X_chunk_s)
        softness[start:end] = s.astype(np.float32)
        pred_all[start:end] = p.astype(np.int8)
        print(f"  scored {end:,}/{n_core:,}")

    out = core[[
        "core_row", "global_idx", "job_dir", "temperature_K", "li_id",
        "x0", "y0", "z0", "radial0_A", "zdist0_A",
        "Dcum_D2min_A", "MSD_A2", "final_disp_A", "path_length_A",
        "merged_row", "label", "label_name", "split"
    ]].copy()
    out["softness_S"] = softness
    out["label_pred"] = pred_all
    out["pred_name"] = np.where(pred_all == 1, "mobile", "immobile")
    out.to_csv(OUTDIR / "all_core_li_softness_S_svm_Dcum_MSD_top15_noLiLi.csv", index=False)

    coef = clf.coef_.reshape(-1).astype(np.float64)
    intercept = np.array(clf.intercept_, dtype=np.float64)
    np.savez(
        OUTDIR / "svm_softness_model_scaler_Dcum_MSD_top15_noLiLi.npz",
        coef=coef,
        intercept=intercept,
        scaler_mean=scaler.mean_.astype(np.float64),
        scaler_scale=scaler.scale_.astype(np.float64),
        feature_cols=feat_cols,
        C=np.array([C_VALUE], dtype=float),
        thresholds=np.array([
            thresholds["dcum_low"], thresholds["dcum_high"],
            thresholds["msd_low"], thresholds["msd_high"],
        ], dtype=float),
    )

    top_coef = pd.DataFrame({
        "feature": feat_names_used,
        "coef": coef,
        "abs_coef": np.abs(coef),
    }).sort_values("abs_coef", ascending=False)
    top_coef.to_csv(OUTDIR / "svm_feature_coefficients.csv", index=False)

    print("=" * 80)
    print("Done")
    print("=" * 80)
    print("Output directory:", OUTDIR)
    print("Total seconds:", time.time() - t0)


if __name__ == "__main__":
    main()
