# Spherical Grain-Boundary Workflow

Python tools for building spherical grain boundaries, running LAMMPS jobs,
and analyzing trajectories. Run the commands below from the repository root.

## Analyze the included trajectory

The [GB431 example](examples/gb431_973K/README.md) runs locally without LAMMPS,
a scheduler, or a potential file. With Python 3.10 or newer:

```sh
python -m pip install numpy scipy
python examples/gb431_973K/check_example.py
```

To export Li softness scores instead:

```sh
python analysis/softness/score.py examples/gb431_973K/traj_T973.15.lammpstrj.gz --out softness.csv
```

## Run a construction workflow

```sh
conda env create -f environment.yml
conda activate spherical-gb
python -m pip install -e .
cp configs/workflow.example.yaml configs/workflow.local.yaml
```

Edit the local YAML to set the bulk structure, orientation table, bulk energy
reference, species order, potential and scheduler settings. LAMMPS atom
types follow the order in `material.species_order`. See the
[configuration template](configs/workflow.example.yaml) or the
[LLZO configuration](examples/llzo/config.yaml).

```sh
python scripts/submit_gb_workflow.py --config configs/workflow.local.yaml --start-row 0 --stop-row 1 --dry-run
```

Row indices are zero-based; the stop index is exclusive. Remove `--dry-run`
to submit on a machine configured with Jobflow, jobflow-remote, qtoolkit,
LAMMPS and your potential plugin. Potential files are not included.

## Where to find things

| Path | Purpose |
| --- | --- |
| [src/spherical_gb](src/spherical_gb/) | Geometry, optimization, relaxation and transport workflow |
| [analysis/softness](analysis/softness/) | Feature extraction, merging, SVM training and scoring |
| [examples/single_gb](examples/single_gb/) | Single-orientation workflow example |
| [inputs](inputs/) | Bulk structure, reference energies and orientation table |
| [results](results/README.md) | Result table, structure archive downloads, GB ID mapping and checksums |
| [docs/DATA_DICTIONARY.md](docs/DATA_DICTIONARY.md) | Table columns and units |

The software is [MIT licensed](LICENSE). Citation metadata: [CITATION.cff](CITATION.cff).
