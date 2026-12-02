#!/usr/bin/env python3
"""Extract per-Li Dcum labels and static radial features from LLZO GB jobs.

This is intended to run on the HPC where the job directories live.  It reads an
outputs.txt file with one job directory per global GB index, skips blank/missing
rows, and writes a compact feature matrix plus a metadata CSV.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
from pathlib import Path

import numpy as np

try:
    from scipy.spatial import cKDTree
except Exception:  # pragma: no cover - handled at runtime on HPC
    cKDTree = None


TYPE_NAMES = {1: "Li", 2: "La", 3: "Zr", 4: "O"}


def open_trajectory(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open(encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--outputs", type=Path, required=True, help="outputs.txt with job paths; blank lines are skipped")
    parser.add_argument("--out-prefix", type=Path, required=True, help="Output prefix, without extension")
    parser.add_argument("--temperature", type=float, default=973.15, help="Trajectory temperature to use")
    parser.add_argument("--dr", type=float, default=0.2, help="Radial bin width in Angstrom")
    parser.add_argument("--rcut", type=float, default=10.0, help="Radial cutoff in Angstrom")
    parser.add_argument("--gaussian-sigma", type=float, default=0.1, help="Gaussian width delta for G(i,r), in Angstrom")
    parser.add_argument("--dmin-cutoff", type=float, default=5.0, help="Neighbor cutoff for Falk-Langer Dmin^2, in Angstrom")
    parser.add_argument("--type-id", type=int, default=1, help="Mobile ion atom type; 1 is Li")
    parser.add_argument("--rcore", type=float, default=35.0, help="li_core spherical radius in Angstrom")
    parser.add_argument("--dz", type=float, default=15.0, help="li_core slab half-thickness in Angstrom")
    parser.add_argument("--start-index", type=int, default=0, help="First global outputs.txt row to consider")
    parser.add_argument("--end-index", type=int, default=None, help="Stop before this global outputs.txt row")
    parser.add_argument("--max-dirs", type=int, default=None, help="Stop after this many valid job dirs")
    parser.add_argument("--max-li-per-gb", type=int, default=None, help="Randomly sample at most this many Li per GB")
    parser.add_argument("--seed", type=int, default=7)
    parser.add_argument("--no-com-correct", action="store_true", help="Disable selected-Li COM correction for Dcum")
    return parser.parse_args()


def read_lammps_data(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    bounds = np.zeros((3, 2), dtype=np.float64)
    for line in lines:
        if "xlo xhi" in line:
            p = line.split()
            bounds[0] = [float(p[0]), float(p[1])]
        elif "ylo yhi" in line:
            p = line.split()
            bounds[1] = [float(p[0]), float(p[1])]
        elif "zlo zhi" in line:
            p = line.split()
            bounds[2] = [float(p[0]), float(p[1])]

    atoms_header = None
    for i, line in enumerate(lines):
        if line.strip().startswith("Atoms"):
            atoms_header = i
            break
    if atoms_header is None:
        raise ValueError(f"No Atoms section in {path}")

    i = atoms_header + 1
    while i < len(lines) and not lines[i].strip():
        i += 1

    atom_lines = []
    while i < len(lines):
        s = lines[i].strip()
        if not s or s[0].isalpha():
            break
        atom_lines.append(s.split("#", 1)[0])
        i += 1

    data = np.loadtxt(atom_lines)
    if data.ndim == 1:
        data = data[None, :]
    ids = data[:, 0].astype(np.int64)
    types = data[:, 1].astype(np.int16)
    positions = data[:, 2:5].astype(np.float64)
    return ids, types, positions, bounds


def parse_traj_frame(handle):
    line = handle.readline()
    if not line:
        return None
    if not line.startswith("ITEM: TIMESTEP"):
        raise ValueError(f"Unexpected trajectory line: {line.rstrip()}")
    step = int(handle.readline().strip())
    if not handle.readline().startswith("ITEM: NUMBER OF ATOMS"):
        raise ValueError("Missing NUMBER OF ATOMS")
    n_atoms = int(handle.readline().strip())
    box_header = handle.readline().strip()
    if not box_header.startswith("ITEM: BOX BOUNDS"):
        raise ValueError("Missing BOX BOUNDS")
    bounds = np.zeros((3, 2), dtype=np.float64)
    for i in range(3):
        p = handle.readline().split()
        bounds[i] = [float(p[0]), float(p[1])]
    atoms_header = handle.readline().strip()
    if not atoms_header.startswith("ITEM: ATOMS"):
        raise ValueError("Missing ATOMS")
    cols = atoms_header.split()[2:]
    col = {name: i for i, name in enumerate(cols)}
    for name in ("id", "type", "x", "y", "z"):
        if name not in col:
            raise ValueError(f"Trajectory missing column {name}; got {cols}")
    ids = np.empty(n_atoms, dtype=np.int64)
    types = np.empty(n_atoms, dtype=np.int16)
    pos = np.empty((n_atoms, 3), dtype=np.float64)
    for i in range(n_atoms):
        p = handle.readline().split()
        ids[i] = int(p[col["id"]])
        types[i] = int(p[col["type"]])
        pos[i] = [float(p[col["x"]]), float(p[col["y"]]), float(p[col["z"]])]
    return step, ids, types, pos, bounds


def select_li_core(ids: np.ndarray, types: np.ndarray, pos: np.ndarray, bounds: np.ndarray, type_id: int, rcore: float, dz: float):
    center = bounds.mean(axis=1)
    rel = pos - center
    radial = np.linalg.norm(rel, axis=1)
    zdist = np.abs(rel[:, 2])
    mask = (types == type_id) & (radial <= rcore) & (zdist <= dz)
    return center, ids[mask], pos[mask], radial[mask], zdist[mask]


def align_positions(reference_ids: np.ndarray, frame_ids: np.ndarray, frame_pos: np.ndarray) -> np.ndarray:
    """Return frame_pos reordered to reference_ids."""
    if np.array_equal(reference_ids, frame_ids):
        return frame_pos
    order = {int(atom_id): i for i, atom_id in enumerate(frame_ids)}
    try:
        indices = np.array([order[int(atom_id)] for atom_id in reference_ids], dtype=np.int64)
    except KeyError as exc:
        raise ValueError(f"Trajectory frame is missing atom id {exc.args[0]}") from exc
    return frame_pos[indices]


def falk_langer_dmin2_for_pair(
    prev_pos: np.ndarray,
    curr_pos: np.ndarray,
    selected_indices: np.ndarray,
    cutoff: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute Falk-Langer Dmin^2 for selected centers over one frame interval.

    For each selected center i, neighbors j are selected from the previous frame
    using |r_j(t)-r_i(t)| <= cutoff.  The best affine matrix M is found by
    least squares from R_ij(t) @ M ~= R_ij(t+dt).  Dmin^2 is the mean squared
    residual over those neighbors, matching the 1/z normalization in the PRL
    definition.
    """
    if cKDTree is None:
        raise ImportError("scipy.spatial.cKDTree is required for Dmin^2 extraction")

    tree = cKDTree(prev_pos)
    dmin2 = np.full(selected_indices.size, np.nan, dtype=np.float64)
    neighbor_counts = np.zeros(selected_indices.size, dtype=np.int32)

    for out_i, center_idx in enumerate(selected_indices):
        neigh = tree.query_ball_point(prev_pos[center_idx], cutoff)
        neigh = np.asarray([j for j in neigh if j != center_idx], dtype=np.int64)
        neighbor_counts[out_i] = neigh.size
        if neigh.size < 3:
            continue

        r0 = prev_pos[neigh] - prev_pos[center_idx]
        r1 = curr_pos[neigh] - curr_pos[center_idx]
        affine, *_ = np.linalg.lstsq(r0, r1, rcond=None)
        residual = r1 - r0 @ affine
        dmin2[out_i] = float(np.mean(np.sum(residual * residual, axis=1)))

    return dmin2, neighbor_counts


def compute_motion_descriptors(
    traj_path: Path,
    type_id: int,
    rcore: float,
    dz: float,
    dmin_cutoff: float,
    com_correct: bool,
    max_centers: int | None,
    rng: np.random.Generator,
):
    with open_trajectory(traj_path) as handle:
        first = parse_traj_frame(handle)
        if first is None:
            raise ValueError(f"Empty trajectory: {traj_path}")
        _step, ids, types, pos, bounds = first
        center, selected_ids, pos0, radial0, zdist0 = select_li_core(ids, types, pos, bounds, type_id, rcore, dz)
        if selected_ids.size == 0:
            raise ValueError("No selected Li atoms")
        n_li_core_total = int(selected_ids.size)
        if max_centers is not None and selected_ids.size > max_centers:
            keep_initial = np.sort(rng.choice(np.arange(selected_ids.size), size=max_centers, replace=False))
            selected_ids = selected_ids[keep_initial]
            pos0 = pos0[keep_initial]
            radial0 = radial0[keep_initial]
            zdist0 = zdist0[keep_initial]

        id_to_index = {int(atom_id): i for i, atom_id in enumerate(ids)}
        selected_indices = np.array([id_to_index[int(atom_id)] for atom_id in selected_ids], dtype=np.int64)

        prev_all_pos = pos.copy()
        prev_selected_pos = pos0.copy()
        first_com = pos0.mean(axis=0)
        prev_com = first_com.copy()
        dcum_d2min = np.zeros(selected_ids.size, dtype=np.float64)
        path_length = np.zeros(selected_ids.size, dtype=np.float64)
        dmin2_sum = np.zeros(selected_ids.size, dtype=np.float64)
        dmin2_valid_counts = np.zeros(selected_ids.size, dtype=np.int32)
        neighbor_count_sum = np.zeros(selected_ids.size, dtype=np.float64)
        final = pos0.copy()
        n_frames = 1

        while True:
            frame = parse_traj_frame(handle)
            if frame is None:
                break
            _step, frame_ids, _types, frame_pos, _bounds = frame
            curr_all_pos = align_positions(ids, frame_ids, frame_pos)
            current = curr_all_pos[selected_indices]

            dmin2, neighbor_counts = falk_langer_dmin2_for_pair(
                prev_pos=prev_all_pos,
                curr_pos=curr_all_pos,
                selected_indices=selected_indices,
                cutoff=dmin_cutoff,
            )
            valid = np.isfinite(dmin2)
            dcum_d2min[valid] += np.sqrt(dmin2[valid])
            dmin2_sum[valid] += dmin2[valid]
            dmin2_valid_counts[valid] += 1
            neighbor_count_sum += neighbor_counts

            if com_correct:
                current_com = current.mean(axis=0)
                step_disp = (current - current_com) - (prev_selected_pos - prev_com)
                prev_com = current_com
            else:
                step_disp = current - prev_selected_pos
            path_length += np.linalg.norm(step_disp, axis=1)
            prev_all_pos = curr_all_pos
            prev_selected_pos = current
            final = current
            n_frames += 1

    if com_correct:
        final_disp = (final - final.mean(axis=0)) - (pos0 - first_com)
    else:
        final_disp = final - pos0
    return {
        "all_initial_ids": ids,
        "all_initial_types": types,
        "all_initial_positions": pos,
        "selected_ids": selected_ids,
        "initial_positions": pos0,
        "radial0": radial0,
        "zdist0": zdist0,
        "Dcum_D2min_A": dcum_d2min,
        "path_length_A": path_length,
        "Dmin2_mean_A2": np.divide(
            dmin2_sum,
            dmin2_valid_counts,
            out=np.full_like(dmin2_sum, np.nan),
            where=dmin2_valid_counts > 0,
        ),
        "Dmin2_valid_intervals": dmin2_valid_counts,
        "Dmin2_neighbor_count_mean": neighbor_count_sum / max(n_frames - 1, 1),
        "final_displacement": np.linalg.norm(final_disp, axis=1),
        "n_frames": n_frames,
        "n_li_core_total": n_li_core_total,
        "center": center,
    }


def feature_names(dr: float, rcut: float) -> list[str]:
    centers = radial_centers(dr, rcut)
    names = []
    for type_id in sorted(TYPE_NAMES):
        element = TYPE_NAMES[type_id]
        for r in centers:
            names.append(f"G_Li-{element}_r{r:.2f}")
    return names


def radial_centers(dr: float, rcut: float) -> np.ndarray:
    n_points = int(round(rcut / dr))
    return np.arange(1, n_points + 1, dtype=np.float64) * dr


def gaussian_radial_features(
    center_ids: np.ndarray,
    center_pos: np.ndarray,
    all_ids: np.ndarray,
    all_types: np.ndarray,
    all_pos: np.ndarray,
    dr: float,
    rcut: float,
    gaussian_sigma: float,
    batch_size: int = 64,
) -> np.ndarray:
    centers = radial_centers(dr, rcut)
    n_centers = centers.size
    type_order = sorted(TYPE_NAMES)
    type_to_offset = {type_id: k * n_centers for k, type_id in enumerate(type_order)}
    X = np.zeros((center_pos.shape[0], n_centers * len(type_order)), dtype=np.float32)

    all_ids = all_ids.astype(np.int64, copy=False)
    search_cutoff = rcut + 4.0 * gaussian_sigma
    for start in range(0, center_pos.shape[0], batch_size):
        stop = min(start + batch_size, center_pos.shape[0])
        for local_i, center in enumerate(center_pos[start:stop], start=start):
            d = np.linalg.norm(all_pos - center, axis=1)
            keep = (d > 1e-8) & (d <= search_cutoff)
            distances = d[keep]
            neigh_types = all_types[keep]
            for type_id in type_order:
                tmask = neigh_types == type_id
                if np.any(tmask):
                    delta = distances[tmask, None] - centers[None, :]
                    values = np.exp(-0.5 * (delta / gaussian_sigma) ** 2).sum(axis=0)
                    X[local_i, type_to_offset[type_id] : type_to_offset[type_id] + n_centers] = values
    return X


def main() -> None:
    args = parse_args()
    rng = np.random.default_rng(args.seed)
    paths = args.outputs.read_text(encoding="utf-8", errors="ignore").splitlines()
    end = len(paths) if args.end_index is None else min(args.end_index, len(paths))

    X_parts = []
    meta_rows = []
    job_summaries = []
    valid_dirs = 0
    failed = []

    for global_idx in range(args.start_index, end):
        job_dir_text = paths[global_idx].strip()
        if not job_dir_text:
            continue
        job_dir = Path(job_dir_text)
        if args.max_dirs is not None and valid_dirs >= args.max_dirs:
            break
        try:
            traj_path = job_dir / f"traj_T{args.temperature}.lammpstrj"
            if not traj_path.exists():
                traj_path = traj_path.with_suffix(".lammpstrj.gz")
            if not traj_path.exists():
                raise FileNotFoundError(f"Missing {traj_path.name}")
            dyn = compute_motion_descriptors(
                traj_path=traj_path,
                type_id=args.type_id,
                rcore=args.rcore,
                dz=args.dz,
                dmin_cutoff=args.dmin_cutoff,
                com_correct=not args.no_com_correct,
                max_centers=args.max_li_per_gb,
                rng=rng,
            )
            all_ids = dyn["all_initial_ids"]
            all_types = dyn["all_initial_types"]
            all_pos = dyn["all_initial_positions"]
            selected_ids = dyn["selected_ids"]
            keep = np.arange(selected_ids.size)

            id_to_static = {int(atom_id): i for i, atom_id in enumerate(all_ids)}
            static_indices = np.array([id_to_static[int(atom_id)] for atom_id in selected_ids[keep]], dtype=np.int64)
            static_pos = all_pos[static_indices]
            X = gaussian_radial_features(
                center_ids=selected_ids[keep],
                center_pos=static_pos,
                all_ids=all_ids,
                all_types=all_types,
                all_pos=all_pos,
                dr=args.dr,
                rcut=args.rcut,
                gaussian_sigma=args.gaussian_sigma,
            )
            X_parts.append(X)

            for row_i, atom_id in enumerate(selected_ids[keep]):
                p = dyn["initial_positions"][keep[row_i]]
                meta_rows.append(
                    {
                        "row": len(meta_rows),
                        "global_idx": global_idx,
                        "job_dir": str(job_dir),
                        "temperature_K": args.temperature,
                        "li_id": int(atom_id),
                        "x0": float(p[0]),
                        "y0": float(p[1]),
                        "z0": float(p[2]),
                        "radial0_A": float(dyn["radial0"][keep[row_i]]),
                        "zdist0_A": float(dyn["zdist0"][keep[row_i]]),
                        "Dcum_D2min_A": float(dyn["Dcum_D2min_A"][keep[row_i]]),
                        "Dmin2_mean_A2": float(dyn["Dmin2_mean_A2"][keep[row_i]]),
                        "Dmin2_valid_intervals": int(dyn["Dmin2_valid_intervals"][keep[row_i]]),
                        "Dmin2_neighbor_count_mean": float(dyn["Dmin2_neighbor_count_mean"][keep[row_i]]),
                        "path_length_A": float(dyn["path_length_A"][keep[row_i]]),
                        "final_disp_A": float(dyn["final_displacement"][keep[row_i]]),
                        "n_frames": int(dyn["n_frames"]),
                    }
                )

            job_summaries.append(
                {
                    "global_idx": global_idx,
                    "job_dir": str(job_dir),
                    "n_li_core": int(dyn["n_li_core_total"]),
                    "n_li_written": int(keep.size),
                    "n_frames": int(dyn["n_frames"]),
                    "Dcum_D2min_mean_A": float(np.nanmean(dyn["Dcum_D2min_A"])),
                    "Dcum_D2min_p90_A": float(np.nanquantile(dyn["Dcum_D2min_A"], 0.90)),
                    "path_length_mean_A": float(np.mean(dyn["path_length_A"])),
                }
            )
            valid_dirs += 1
            print(f"[OK] idx={global_idx} li={keep.size}/{selected_ids.size} dir={job_dir}", flush=True)
        except Exception as exc:
            failed.append({"global_idx": global_idx, "job_dir": job_dir_text, "error": repr(exc)})
            print(f"[FAIL] idx={global_idx} dir={job_dir_text} error={exc!r}", flush=True)

    if not X_parts:
        raise SystemExit("No features were extracted.")

    X_all = np.vstack(X_parts).astype(np.float32, copy=False)
    args.out_prefix.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.out_prefix.with_suffix(".npz"), X=X_all)

    names = feature_names(args.dr, args.rcut)
    args.out_prefix.with_suffix(".features.json").write_text(json.dumps(names, indent=2), encoding="utf-8")

    with args.out_prefix.with_suffix(".meta.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(meta_rows[0].keys()))
        writer.writeheader()
        writer.writerows(meta_rows)

    summary = {
        "outputs": str(args.outputs),
        "out_prefix": str(args.out_prefix),
        "temperature_K": args.temperature,
        "dr_A": args.dr,
        "rcut_A": args.rcut,
        "gaussian_sigma_A": args.gaussian_sigma,
        "dmin_cutoff_A": args.dmin_cutoff,
        "feature_definition": "Gaussian radial structure functions G_XY(i;r)=sum_j exp[-(Rij-r)^2/(2*sigma^2)] from trajectory first frame",
        "label_definition": "Dcum_D2min_A=sum_t sqrt(Dmin2_i(t,t+dt)); Dmin2 uses Falk-Langer least-squares local affine residual",
        "rcore_A": args.rcore,
        "dz_A": args.dz,
        "com_corrected": not args.no_com_correct,
        "valid_dirs": valid_dirs,
        "num_li_rows": int(X_all.shape[0]),
        "num_features": int(X_all.shape[1]),
        "failed": failed,
        "jobs": job_summaries,
    }
    args.out_prefix.with_suffix(".summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps({k: summary[k] for k in ("valid_dirs", "num_li_rows", "num_features")}, indent=2), flush=True)


if __name__ == "__main__":
    main()
