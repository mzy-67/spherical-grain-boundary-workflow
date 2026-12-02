# GB431: one full trajectory, two worked analyses

This example contains one original 50 ps production trajectory at 973.15 K,
not the complete trajectory collection. The dump includes all four elements,
all atoms and all 101 stored frames (0.5 ps spacing). The input is the
simulation input with the potential path made relative and stale comments
corrected; the potential is not redistributed. No simulation is required.

From the repository root, with Python 3.10+, NumPy and SciPy installed:

~~~sh
python examples/gb431_973K/check_example.py
~~~

The script takes the fixed set of Li IDs selected in the input structure
(35 angstrom inner sphere intersected with a +/-15 angstrom slab), follows
them from the start of production and subtracts their center-of-mass motion.
It checks the coordinate-derived single-origin MSD against the stored LAMMPS
MSD at every shared timestamp. The published-protocol fit uses the original
1 fs MSD output, not an interpolation of the coarser coordinate dump:
fit total MSD over 10-50 ps and divide the slope by six. Expected results:
2,627 Li, D = 5.09499533e-10 m^2/s and sigma_NE = 23.5935131 S/m.

## Softness

The same example scores a first-frame core Li using the archived 973.15 K
linear SVM in [analysis/softness](../../analysis/softness). For each Li, the
first saved frame provides element-resolved sums of Gaussian functions of
neighbor distance, centered every 0.1 angstrom from 0.1 through 12.0 angstrom,
width 0.1 angstrom. Neighbors are searched out to 12.4 angstrom to include
Gaussian tails. The classifier retains 360 Li-La, Li-Zr and Li-O features,
excluding Li-Li. Its selection uses the initial 3D distance from the sphere
center <30 angstrom and absolute normal distance <10 angstrom.

Training labels use the pooled core-ion distribution. Both cumulative
nonaffine displacement (sum of square roots of successive-frame Dmin-squared,
5 angstrom neighbor radius) and per-ion squared displacement must be at or
above their 85th percentiles for positive labels, or at or below their 15th
percentiles for negative labels. Intermediate ions are scored but not used
to fit the classifier. Groups are GBs (80/20 group split, seed 42).
StandardScaler is fitted on training features only. The balanced LinearSVC
uses C=1, tolerance 1e-4, 5000 maximum iterations. S is the signed decision
score on standardized features, not a probability or a normalized geometric
distance. Model coefficients, intercept, scales, column indices and label
thresholds are in the supplied NPZ.

Reference check: Li ID 2 in the first stored frame has S = 0.7406191.

To extract the single-trajectory features and labels' input variables:

~~~sh
cd examples/gb431_973K
gzip -dk traj_T973.15.lammpstrj.gz
printf '.\n' > jobs.txt
python ../../analysis/softness/extract_li_softness_dataset.py --outputs jobs.txt --out-prefix extracted/gb431 --temperature 973.15 --dr 0.1 --rcut 12 --gaussian-sigma 0.1 --dmin-cutoff 5 --rcore 35 --dz 15
~~~

The extractor's global index is a row offset in the supplied job list,
not the published GB ID. Here row 0 denotes GB431. The merger and training
source are included for inspection; full retraining needs the multi-GB
feature matrix and metadata, not just this example. To use the training
script with those data, install pandas and scikit-learn and point
SOFTNESS_DATA at the merged data directory.
