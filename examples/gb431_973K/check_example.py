"""Reproduce a tracer transport result and evaluate the archived linear SVM."""
import gzip
from pathlib import Path
import sys

import numpy as np
from scipy.constants import Boltzmann, elementary_charge

HERE = Path(__file__).resolve().parent
SOFT = HERE.parents[1] / "analysis" / "softness"
sys.path.insert(0, str(SOFT))
from extract_li_softness_dataset import (parse_traj_frame,
                                         read_lammps_data, select_li_core)
from score import score_frame


def main():
    ids, types, positions, bounds = read_lammps_data(HERE / "gb_sorted.data")
    _, cohort, *_ = select_li_core(ids, types, positions, bounds, 1, 35., 15.)
    ref = np.loadtxt(HERE / "original_msd.dat.gz")
    np.testing.assert_array_equal(ref[:, 0], np.arange(50001))
    expected = np.arange(0, 50001, 500)
    steps, msd = [], []
    with gzip.open(HERE / "traj_T973.15.lammpstrj.gz", "rt") as stream:
        while (frame := parse_traj_frame(stream)) is not None:
            step, fid, ft, xyz, box = frame
            order = np.argsort(fid)
            np.testing.assert_array_equal(fid[order], np.sort(ids))
            np.testing.assert_array_equal(ft[order], types[np.argsort(ids)])
            pos = xyz[order[np.searchsorted(fid[order], np.sort(cohort))]]
            if not steps:
                origin = pos.copy()
                _, scores = score_frame(frame, [2])
                print(f"First-frame Li ID 2: SVM decision score = {scores[0]:.7f}")
            dr = pos - origin
            dr -= dr.mean(axis=0)
            steps.append(step)
            msd.append(np.square(dr).sum(axis=1).mean())
    np.testing.assert_array_equal(steps, expected)
    error = np.max(np.abs(ref[expected, 4] - msd))
    if error > 0.002:
        raise ValueError(f"Mismatch with archived MSD: {error} A^2")
    fit = (ref[:, 0] >= 10000) & (ref[:, 0] <= 50000)
    diffusion = np.polyfit(ref[fit, 0] * 0.001, ref[fit, 4], 1)[0] / 6 * 1.e-8
    volume = np.pi * 30. * (35.**2 - 15.**2 / 3.)
    sigma = len(cohort) / volume * 1.e30 * elementary_charge**2 * diffusion / (Boltzmann * 973.15)
    print(f"Frames: {len(steps)}; Li cohort: {len(cohort)}; max MSD discrepancy: {error:.6g} A^2")
    print(f"D = {diffusion:.9g} m^2/s; Nernst-Einstein conductivity = {sigma:.8g} S/m")


if __name__ == "__main__":
    main()
