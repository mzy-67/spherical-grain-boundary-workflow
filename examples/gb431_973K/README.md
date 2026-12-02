# GB431 trajectory example

Run from the repository root with Python 3.10+, NumPy and SciPy.
Both commands read the compressed dump directly.

| Command | Output |
| --- | --- |
| `python examples/gb431_973K/check_example.py` | Checks trajectory MSD against the stored MSD; prints diffusion, conductivity and one Li score |
| `python analysis/softness/score.py examples/gb431_973K/traj_T973.15.lammpstrj.gz --li-id 2` | Prints a CSV row with the selected atom's ID and softness |

Omit `--li-id` to score all core Li atoms in the first frame. Use
`--out scores.csv` to write a file. For your own dump, keep the columns
`id type x y z` and the type mapping `1=Li, 2=La, 3=Zr, 4=O`.
The scorer expects a box-centered spherical LLZO model.

## Included files

| File | Used for |
| --- | --- |
| `traj_T973.15.lammpstrj.gz` | One full-atom LAMMPS trajectory |
| `gb_sorted.data` | Initial structure and atom IDs |
| `original_msd.dat.gz` | Reference MSD for the transport check |
| `original.in` | LAMMPS input; post-processing does not require the potential |

## Feature extraction

```sh
cd examples/gb431_973K
printf '.\n' > jobs.txt
python ../../analysis/softness/extract_li_softness_dataset.py --outputs jobs.txt --out-prefix extracted/gb431 --dr 0.1 --rcut 12
```

This writes the feature matrix (`.npz`), feature names, per-ion metadata
and a run summary. Job-list indices are row offsets, not GB IDs.
The [training script](../../analysis/softness/train_svm_softness_Dcum_MSD_top15_noLiLi.py)
requires pandas, scikit-learn and a merged multi-GB dataset; the included
weights are ready for scoring without retraining.
