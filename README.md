# PoreExplorer-PETK

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Python](https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12-blue.svg)](https://www.python.org/)
[![Status](https://img.shields.io/badge/status-beta-orange.svg)]()

**PoreExplorer Toolkit (PETK)** is a VMD-based GUI plus a Python package
(`nanopore-sem`) for setting up and running **Steric Exclusion Model (SEM)**
calculations on nanopore systems. It pairs an interactive Tcl/Tk front-end
inside [VMD](https://www.ks.uiuc.edu/Research/vmd/) with a DOLFINx-powered
finite-element solver that runs in parallel via MPI.

Use it to:

- Build cylindrical, conical, double-cone, elliptical, biological, or arbitrary-geometry pores.
- Position analyte structures (PDB) inside the pore and translate them along z.
- Solve the Laplace problem for ionic current with steric exclusion at every frame.
- Produce ionic-current vs. translocation-distance traces for benchmarking
  against experimental nanopore data.

## Repository layout

```
.
├── petk/                  # VMD GUI (Tcl/Tk) — petk_gui.tcl + tab1/2/3
│   ├── analytes/          # Example analyte PDBs
│   ├── shapes/            # Pore-geometry templates
│   └── Demo/              # Demo inputs and reference outputs
├── sem/                   # Python package: nanopore-sem
│   ├── cli.py             # `sem` entry point (works in serial and under mpirun)
│   ├── pore_geometry.py   # Geometry builders and distance fields
│   ├── vertical_movement_sem.py  # Translocation driver
│   ├── conductivity_models.py
│   ├── structure_preparation.py
│   ├── van_der_waals.py
│   ├── visualization.py
│   ├── gpu_solver.py      # `--backend gpu`: the same FEM, batched on a GPU (PyTorch)
│   └── scripts/           # pdb2xyz, gen_dist, resample_bin, benchmark_gpu
├── 1AOI.pdb / centered_1AOI.pdb   # Example nucleosome analyte
├── config.json            # Example run config produced by the GUI
├── environment.yml        # Conda env (DOLFINx + MPI + Python deps)
├── setup.py               # `pip install -e .`
└── LICENSE
```

## Prerequisites

- [VMD](https://www.ks.uiuc.edu/Research/vmd/) (1.9.3 or newer) for the GUI.
- [Anaconda or Miniconda](https://docs.conda.io/en/latest/miniconda.html) for
  the Python solver environment.
- A working MPI implementation; `environment.yml` pulls `mpich` from
  conda-forge by default.

## Installation

```bash
# 1. Clone
git clone https://github.com/PeterGPH/PETK-Pore_Explorer_Toolkit.git
cd PETK-Pore_Explorer_Toolkit

# 2. Create the conda env (DOLFINx + MPI + numerical core)
conda env create -f environment.yml
conda activate sem-env

# 3. Install the Python package in editable mode
pip install -e .

# 4. (Optional) verify the install
sem --help
```

## Quick start (GUI)

Launch VMD and open the **Tk Console** from the *Extensions* menu:

```tcl
source /path/to/PoreExplorer-PETK/petk/petk_gui.tcl
::PETK::gui::petk_gui
```

Or load it as a package:

```tcl
set petk_root "/path/to/PoreExplorer-PETK/petk"
lappend auto_path $petk_root
package require petk_gui
::PETK::gui::petk_gui
```

The GUI walks you through three tabs: **Nanopore** (build geometry),
**Analyte** (load and align a PDB), and **SEM** (configure voltage, grid
resolution, z-range, and run). It writes a `config.json` and invokes the
`sem` CLI for you.

## Quick start (CLI / headless)

Run a SEM calculation directly from a config:

```bash
sem run config.json
```

Run in parallel — `mpi4py` inside `sem.cli:main` picks up the MPI rank
automatically, so the same `sem` entry point works under `mpirun`:

```bash
mpirun -n 8 sem run config.json
```

Other available subcommands: `sem open_pore config.json` (open-pore current
only), `sem preview_only config.json`, `sem rotation_scan config.json`, and
`sem create_config <pore_type>` to write an example config file. Run
`sem --help` for the full list.

A minimal `config.json` is included at the repo root and reproduces a
1AOI nucleosome translocating through a 100 Å cylindrical pore.

## GPU backend

Every solving command takes `--backend gpu`. It solves the same P1 finite-element problem as the
DOLFINx backend on a GPU, for many z positions or orientations at once, and writes the same
output files:

```bash
sem run config.json --backend gpu            # z scan: <prefix>_results.txt (+ ARBD grids if configured)
sem open_pore config.json --backend gpu      # <prefix>_open_pore_current.txt
sem rotation_scan config.json . angles.txt --mode run --backend gpu   # rotation_results.csv, hybrid_currents.csv
sem rotation_scan config.json . angles.txt --mode open_pore --backend gpu
```

`preview_only` solves nothing, so `--backend` does not change it.

**How it matches the FEM.** DOLFINx `create_box` splits every cube into the 6 Kuhn tetrahedra
around its main diagonal. On that mesh the P1 stiffness matrix couples each vertex only to its 6
axis neighbours: an axis edge gets (area / length) / 6 times the sum of the conductivity of the 6
tetrahedra around it, and the diagonal edges get exactly zero. The GPU builds that stencil
directly, samples the conductivity at the tetrahedron centroids with the FEM's own rule (pore
interpolator, nearest atom centre within `cutoff`, conductivity model). It solves with
multigrid-preconditioned conjugate gradients from the open-pore solution. By default it reports the
current from the dissipated power; `--gpu-current flux` reports the FEM's own top-facet flux.

**Install.** Add PyTorch with the CUDA build for your GPU to the solver environment, e.g.
`pip install torch --index-url https://download.pytorch.org/whl/cu128` (the `gpu` extra in
`setup.py` lists it). If PyTorch then fails to import NumPy with a `GLIBCXX` error, put the conda
environment's `lib` folder first: `export LD_LIBRARY_PATH=$CONDA_PREFIX/lib:$LD_LIBRARY_PATH`.

**Options.**

| option | default | meaning |
|---|---|---|
| `--gpu-method` | `fem` | `fem`: the FEM above. `fv`: cell-centred finite volumes (faster, but a different discretisation: 0.2-0.45 blockade points above the FEM at 1 Å) |
| `--gpu-current` | `power` | `power`: dissipated power / voltage (float32, 8 iterations). `flux`: the FEM's top-facet flux (float64, 14 iterations; 1.2-2.5x slower). Converged, the two differ by at most 0.014 blockade points and have the same grid error |
| `--gpu-batch` | 64 | z positions or orientations per GPU batch |
| `--gpu-compile` | off | `torch.compile` the solve: 2.4-3.6x faster per case after a one-off compile of 2-6 minutes per grid size |
| `--gpu-open-iters` | 100 | CG iterations of the open-pore solve |
| `--gpu-iters`, `--gpu-dtype`, `--gpu-device` | | override the defaults above |

**Accuracy.** With `--gpu-current flux`, on 2,880 test cases (6 proteins, 4 pores, 1.0 / 1.5 / 2.0 Å
grids, cutoffs 5 and 6 Å) the GPU blockade agrees with the DOLFINx backend to 7e-5 points on average
and 0.009 points at worst, and the open-pore current to 2e-7. The default power current is a
different estimate of the same current: on an eGFP benchmark (5 orientations at 2 positions in an 8
nm cylinder, 160 Å box) its 8 float32 iterations stay within 4.4e-4 points of its converged value at
2-1 Å (1.4e-3 at 0.75 and 0.5 Å), against up to 0.013 points for the flux's 14 float64 iterations.
Converged, its blockade lies 3e-4 to 5e-4 points above the flux's on average (at most 0.014 points
apart at 2 Å and 0.007 at 1 Å), the open-pore currents agree to 3e-6, and both currents have the
same grid error (-0.026 points at 1 Å against a 0.5 Å reference). `tests/test_gpu_solver.py` checks
the stencil against an element-by-element assembly, the potential interpolation, and the
conductivity rule.

**Speed and memory** (12 nm box, one A100, batch 64; the DOLFINx backend as one process):

| grid | DOLFINx | GPU, flux | GPU, flux, compiled | GPU memory (batch 64 / 16) | host RAM, DOLFINx / GPU |
|---|---|---|---|---|---|
| 1 Å | 28.4 s | 55 ms (520x) | 15 ms (1,900x) | 21 GB / 5.4 GB | 5.7 GB / 1.6 GB |
| 1.5 Å | 8.3 s | 17 ms (480x) | 5.2 ms (1,600x) | 6.2 GB / 1.6 GB | 1.9 GB / 1.5 GB |
| 2 Å | 2.8 s | 7.9 ms (350x) | 2.8 ms (1,000x) | 2.6 GB / 0.7 GB | 1.0 GB / 1.4 GB |

Times are per orientation, with `--gpu-current flux`; the default power current took 0.85x (2 Å) to
0.40x (1 Å) of the flux time per case on an RTX 3090. GPU memory is the PyTorch peak allocation (the
caching allocator reserves about 1.6 times more) and grows about linearly with `--gpu-batch`; batch
16 is within 5 % of batch 64's speed at 1 Å. One orientation at a time (batch 1) takes 80-135 ms,
because kernel launches dominate.

**Benchmark.** `sem/scripts/benchmark_gpu.py` runs `open_pore`, `run` and `rotation_scan` on both
backends through the CLI and compares the outputs (default workload: `petk/Demo/config.json`):

```bash
python -m sem.scripts.benchmark_gpu --out gpu_benchmark               # demo grid (5 Å)
python -m sem.scripts.benchmark_gpu --grid 2.5 --out gpu_benchmark_2p5
```

Reference output (one A100, `--gpu-current flux`; the DOLFINx backend as one process on the same
node; wall-clock times including process start-up; 1AOI nucleosome, 30 nm box):

| grid | mode | cases | DOLFINx | GPU | speed-up | max abs(d blockade) |
|---|---|---|---|---|---|---|
| 5 Å (demo) | `run` (z scan) | 23 | 103 s | 7.5 s | 14x | 0.001 points |
| 5 Å (demo) | `rotation_scan` | 16 | 75 s | 7.5 s | 10x | 0.0006 points |
| 2.5 Å | `run` (z scan) | 23 | 930 s | 10.2 s | 91x | 0.006 points |
| 2.5 Å | `rotation_scan` | 16 | 650 s | 9.9 s | 66x | 0.005 points |

Most of the GPU time here is start-up and setup (about 7 s), so the speed-up grows with the grid
size and with the number of z positions or orientations.

**Not supported on the GPU:** gmsh meshes (`mesh_engine: gmsh`), `use_charges`, MPI (run one
process per GPU), and ARBD grids from `rotation_scan` (use `run` for one orientation). The GPU
backend applies `prevent_analyte_overlap` exactly as the FEM backend does.

## Solver diagnostics and benchmark options

Every solve records how well it converged, how large the problem was and how much memory it used:

- **GPU backend.** `gpu_timing.json` (in the `rotation_scan` output folder) or
  `<prefix>_gpu_timing.json` (`run`, `open_pore`) holds the stage times (`prepare_s`, `open_pore_s`,
  `sigma_s`, `solve_s`, `run_s`), the grid and cell count, the relative residual
  ||b - A phi|| / ||b|| of the open-pore solve (`open_residual`) and of the analyte cases
  (`max_residual`, `median_residual`; the solves run a fixed number of iterations, so this is the
  check that they converged), the peak host memory (`peak_rss_gb`) and, on CUDA, the peak GPU memory
  allocated and reserved by PyTorch.
- **DOLFINx backend.** The log gives the real mesh size (vertices and cells; with gmsh this differs
  from the reference grid) and, for every solve, the PETSc iteration count and converged reason, with a
  warning if a solve did not converge. `<prefix>_cpu_summary.json` collects the mesh size, the PETSc
  options, the iteration counts, the number of solves that did not converge, and the peak memory per
  rank and over all ranks.

Two config keys serve solver benchmarks:

```json
"pore_geometry": {"pore_type": "cylindrical", "pore_radius": 50.0, "membrane_thickness": 200.0,
                  "wall_profile": "sharp"},
"simulation":    {"petsc_options": {"ksp_type": "cg", "pc_type": "hypre", "ksp_rtol": 1e-8}}
```

- `wall_profile: "sharp"` (cylindrical pores only) replaces the SEM conductivity ramp of the membrane
  by a step at the nominal wall, evaluated exactly at every sample point rather than interpolated
  from a grid. Analytical results for sharp-walled pores (for example the access resistance) then
  apply directly. The default, `"sem"`, keeps the ramp.
- `petsc_options` overrides or adds PETSc options of the DOLFINx potential solve (prefix `sem_`;
  defaults `ksp_type gmres`, `pc_type hypre`, `ksp_rtol 1e-10`, `ksp_max_it 40000`). The same keys
  set through `PETSC_OPTIONS` have no effect, because DOLFINx writes its own dict over them; options
  that are not in the dict, such as `-sem_ksp_monitor` or `-log_view`, still work there.

## Citation

If you use this software in academic work, please cite it via the
`CITATION.cff` at the repo root, or the GitHub "Cite this repository"
button.

## License

Released under the [MIT License](LICENSE).
