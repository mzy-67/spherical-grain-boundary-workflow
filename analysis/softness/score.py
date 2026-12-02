"""Score first-frame core Li atoms in a spherical LLZO LAMMPS dump."""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np

from extract_li_softness_dataset import (
    TYPE_NAMES, gaussian_radial_features, open_trajectory, parse_traj_frame,
)

MODEL = Path(__file__).with_name("svm_softness_model_scaler_Dcum_MSD_top15_noLiLi.npz")


def score_frame(frame, ion_ids=None):
    _, ids, types, pos, bounds = frame
    if set(np.unique(types)) != set(TYPE_NAMES):
        raise ValueError("Expected a full LLZO frame (types 1=Li, 2=La, 3=Zr, 4=O).")
    rel = pos - bounds.mean(axis=1)
    core = (types == 1) & (np.linalg.norm(rel, axis=1) < 30) & (np.abs(rel[:, 2]) < 10)
    if ion_ids is not None:
        missing = sorted(set(ion_ids) - set(ids[core]))
        if missing:
            raise ValueError(f"Not first-frame core Li IDs: {missing}")
        core &= np.isin(ids, ion_ids)
    if not core.any():
        raise ValueError("No Li atoms in the model's core region.")
    rows = np.flatnonzero(core)
    rows = rows[np.argsort(ids[rows])]
    features = gaussian_radial_features(ids[rows], pos[rows], ids, types, pos, 0.1, 12., 0.1)
    with np.load(MODEL, allow_pickle=False) as w:
        x = (features[:, w["feature_cols"]] - w["scaler_mean"]) / w["scaler_scale"]
        return ids[rows], x @ w["coef"] + w["intercept"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dump", type=Path, help="Full-atom dump, plain text or gzip")
    parser.add_argument("--li-id", type=int, action="append", help="Repeat to select IDs; default: all core Li")
    parser.add_argument("--out", type=Path, help="Output CSV; default: standard output")
    args = parser.parse_args()
    with open_trajectory(args.dump) as stream:
        frame = parse_traj_frame(stream)
    if frame is None:
        parser.error("Empty dump")
    try:
        ids, scores = score_frame(frame, args.li_id)
    except ValueError as exc:
        parser.error(str(exc))

    def write_csv(stream):
        writer = csv.writer(stream)
        writer.writerow(("li_id", "softness_S"))
        writer.writerows(zip(ids, scores))

    if args.out is None:
        write_csv(sys.stdout)
    else:
        with args.out.open("w", newline="", encoding="utf-8") as stream:
            write_csv(stream)


if __name__ == "__main__":
    main()
