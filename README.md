# FMT2D — Fast Marching Tomography 2D

**Two-dimensional multi-phase traveltime tomography for OBS wide-angle seismic data**

FMT2D solves the eikonal equation with the Fast Marching Method (FMM) and inverts P-wave
traveltimes for **velocity structure and reflector geometry simultaneously**. Because the
traveltime field covers the whole model space, reflected phases, water-layer multiples and
user-defined phases are handled by specifying a sequence of interfaces (legs) instead of a
ray-by-ray path, which removes the need to predefine complex ray-path combinations.

- Five built-in phases: `Pg`, `PsedP`, `PmP`, `Pg_ss`, `Pg_ss2`
- Arbitrary user-defined phases through a plain-text file (`phases.in`), no recompilation
- Joint, velocity-only, interface-only and automatic alternating inversion modes
- Laplacian, Gaussian and hybrid smoothing; LSQR solver with damping regularization
- Real-data application: 315-km OBS profile, South China Sea (RMS 0.312 s → 0.093 s)

If you use FMT2D in your work, please cite the paper (see [Citation](#citation)).

---

## Contents

1. [Repository layout](#repository-layout)
2. [Installation](#installation)
3. [Quick start](#quick-start)
4. [Reproducing all examples in the paper](#reproducing-all-examples-in-the-paper)
5. [Real-data application (South China Sea)](#real-data-application-south-china-sea)
6. [Custom phases (`phases.in`)](#custom-phases-phasesin)
7. [Input files](#input-files)
8. [Output files](#output-files)
9. [Data availability](#data-availability)
10. [Documentation](#documentation)
11. [Troubleshooting](#troubleshooting)
12. [Citation](#citation)
13. [License and contact](#license-and-contact)

---

## Repository layout

```
FMT2D/
├── Makefile                    # builds bin/fmt2d and bin/invert2d
├── src/                        # Fortran sources (forward, inversion, phases, I/O)
│   ├── fmt2d_main.f90          # forward program entry
│   ├── invert2d_main.f90       # inversion program entry
│   ├── mod_fmt2d.f90           # model / grid / interface data structures
│   ├── mod_phases2d.f90        # phase definitions (built-in + phases.in)
│   ├── propagate2d.f90         # FMM propagation and interface transfer
│   ├── rays2d.f90              # backward ray tracing
│   ├── frechet2d.f90           # Fréchet derivatives
│   ├── inversion2d.f90         # LSQR inversion, smoothing, line search
│   └── read_tomo2d.f90         # smesh / geometry readers
├── bin/                        # prebuilt Linux x86-64 binaries (rebuild recommended)
├── example_inv_vel_only/       # example 1: velocity checkerboard
├── example_inv_joint_moho/     # example 2: velocity + Moho joint inversion
├── example_inv_joint_sed/      # example 3: velocity + base of sediments
├── example_inv_pgss/           # example 4: Pg water-layer multiples
├── SCS_example/                # example 5: real OBS profile (South China Sea)
├── demo_custom_phases/         # user-defined phase set through phases.in
├── run_vel_checkerboard.py     # driver scripts (one per example)
├── run_joint_checkerboard_moho.py
├── run_joint_checkerboard_sed.py
├── run_pgss_checkerboard.py
├── run_scs_inversion.py
└── docs/                       # theory and user manual (PDF / DOCX)
```

Each driver script creates its own working directory, writes all FMT2D input files, runs the
forward and/or inversion programs, and produces the figures used in the paper.

---

## Installation

### Requirements

| Component | Version tested | Notes |
|---|---|---|
| gfortran | 12.3.0 | any recent version should work |
| GNU Make | 4.x | |
| Python | 3.8+ | NumPy, SciPy, Matplotlib (see `requirements.txt`) |

### Linux / macOS

```bash
git clone https://github.com/jnlin-ghj/FMT2D.git
cd FMT2D
make                # produces bin/fmt2d and bin/invert2d
pip install -r requirements.txt
```

### Windows

The Fortran programs are Linux ELF executables. On Windows, build and run them inside WSL:

```powershell
wsl -e bash -c "cd /mnt/d/FMT2D && make && pip3 install -r requirements.txt"
```

The Python driver scripts detect Windows automatically and call the executables through
`wsl`; no manual path editing is needed.

### Verify the build

```bash
echo "0.0 5.0" | ./bin/fmt2d    # should print a usage / version banner, not "not found"
```

---

## Quick start

Run the velocity checkerboard example (generates the model, synthetic traveltimes, inversion
and figures):

```bash
python run_vel_checkerboard.py
```

All outputs are written to `example_inv_vel_only/`. A full list of scripts is given in the
next section.

---

## Reproducing all examples in the paper

Every example is self-contained: the synthetic cases **generate their own velocity model,
interfaces and traveltimes inside the script**, so no external dataset is required. Running
the script reproduces the inversion results and the figures of the corresponding section.

| # | Paper | Script | Working directory | Input data | Main outputs |
|---|---|---|---|---|---|
| 1 | Velocity checkerboard (§4.1) | `run_vel_checkerboard.py` | `example_inv_vel_only/` | generated in script | velocity model, ray paths, residuals |
| 2 | Velocity + Moho (§4.2) | `run_joint_checkerboard_moho.py` | `example_inv_joint_moho/` | generated in script | velocity model, Moho recovery |
| 3 | Velocity + base of sediments (§4.3) | `run_joint_checkerboard_sed.py` | `example_inv_joint_sed/` | generated in script | three comparison schemes |
| 4 | Pg water-layer multiples (§4.4) | `run_pgss_checkerboard.py` | `example_inv_pgss/` | generated in script | four phase combinations |
| 5 | SCS real data (§5) | `run_scs_inversion.py` | `SCS_example/inversion/` | `SCS_example/` (included) | `summary_panel.png`, model, Moho |
| 6 | Custom phases | `demo_custom_phases/` | — | `phases.in` in folder | ray paths for user-defined phases |

Approximate run times on a 4-core desktop: examples 1–4 take a few minutes each; example 5
takes about 20–40 min (8 iterations, 16,974 traveltimes, ~10⁵ velocity nodes).

**Re-running a single figure without repeating the inversion** (example 5):

```bash
python run_scs_inversion.py --plot-only
```

which reads the archived inversion outputs (`vgrid_1_vtype1.smesh`, `iface_4.refl`,
`residuals_*.dat`, `invert_log_latest.txt`) and regenerates `summary_panel.png`.

---

## Real-data application (South China Sea)

`SCS_example/` contains the complete input set of a 315-km-long OBS wide-angle profile:

| File | Content |
|---|---|
| `init_vp.smesh` | initial velocity model, 1051 × 234 nodes (dx = 0.3 km, dz = 0.15 km) |
| `init_moho.dat` | initial Moho, 11–19 km depth, one node per grid column |
| `init_sed_bottom.dat` | base of the sedimentary layer (fixed during inversion) |
| `geom_pg+pmp+pn.dat` | 22 OBS sources; 16,974 picks (11,662 Pg/Pn, 5,312 PmP) |
| `invert2d.in` | inversion control file (8 iterations, joint mode, Gaussian smoothing) |
| `OBS_offset_dep.txt` | station coordinates |

Run:

```bash
python run_scs_inversion.py
```

Result: RMS traveltime residual decreases from **0.312 s to 0.093 s** (Pg/Pn 0.093 s,
PmP 0.093 s); the Moho is adjusted from 11.0–19.0 km to **11.5–21.8 km**, with the largest
deepening between 170 and 210 km along the profile. The five-panel summary figure
(`summary_panel.png`: initial model, ray density, residual histograms, RMS convergence and
final model) is produced at the end of the run.

A complete inversion including plotting runs in about 20–40 minutes and requires no manual
intermediate steps.

---

## Custom phases (`phases.in`)

Phases are described as a sequence of **legs**. Place a `phases.in` file in the run directory;
if the file is absent, the five built-in phases are used (identical to the previous version).

```
# PHASE <id> <name> <n_legs> <weight> <receiver_iface> <direct_water> <offset_min> <offset_max>
# LEG   <region> <vtype> <enter_iface> <exit_iface> <reflect> <headwave>

PHASE 1 Pg     1 1.0 2 1 0.0   1.0e9
LEG   5 1 2 5 0 0

PHASE 2 PsedP  2 1.0 2 0 3.0   1.0e9
LEG   2 1 2 3 0 0
LEG   2 1 3 2 1 0

PHASE 3 PmP    2 1.0 2 0 0.0   1.0e9
LEG   6 1 2 4 0 0
LEG   6 1 4 2 1 1
```

- Interfaces: `1` sea surface, `2` seafloor, `3` base of sediments, `4` Moho, `5` model bottom.
- Regions: `1` water, `2` sediments, `3` lower crust, `4` mantle, `5` = 2+3+4, `6` = 2+3.
- Phase ids must be consecutive from 1 and equal to the phase index in column 4 of `geom.dat`.
- Adjacent legs must share an interface: `enter_iface` of leg *k* = `exit_iface` of leg *k−1*.
- `weight` in `phases.in` overrides `phase_wt_*` in `invert2d.in`.
- `offset_min/offset_max` are used only for automatic phase assignment in forward modelling;
  the inversion always builds rays from the phase index in `geom.dat`.
- Limits: 64 phases, 16 legs per phase, P waves only.

See `demo_custom_phases/` for a complete working example and the manual (Chapter 7) for the
full description of every field.

---

## Input files

| File | Purpose |
|---|---|
| `*.smesh` | velocity grid: `nx nz vwater vair`, then x, seafloor depth, z (relative to seafloor), and one velocity column per x |
| reflection interface files | two columns: `x  z` (absolute depth), one node per grid column |
| `geom.dat` | sources (`S x z nrec`) and receivers (`R x z phase_id time uncertainty`) |
| `invert2d.in` | inversion control parameters (iterations, damping, smoothing, line search) |
| `frechet.in` | which velocity grids / interfaces participate in the inversion |
| `fmt2d.in` | forward control file (model, interfaces, geometry, ray output flags) |
| `phases.in` | optional phase definitions (see above) |

File-by-file descriptions and the meaning of every parameter are given in the manual.

---

## Output files

| File | Content |
|---|---|
| `vgrid_1_vtype1.smesh` | inverted velocity model |
| `iface_4.refl` | inverted Moho (one file per inverted interface) |
| `residuals_initial.dat`, `residuals_final.dat` | traveltime residuals with phase id, uncertainty and chi-squared contribution |
| `ray_density_final.dat` | ray density on the inversion grid |
| `invert_log_latest.txt` | per-iteration log (ndata, RMS, step length, damping) |
| `summary_panel.png` | five-panel summary figure (a–e) |

---

## Data availability

- **Synthetic examples (1–4, 6)** are generated entirely by the provided scripts; no external
  data are needed.
- **Real OBS data (example 5)** are included in `SCS_example/` and are also archived at
  *[repository / DOI to be inserted]*. If a redistribution restriction applies, the same data
  can be obtained from the corresponding author upon reasonable request.

The exact traveltime picks, initial models and control files used in the paper are included,
so every number reported in the manuscript can be regenerated.

---

## Documentation

- `docs/FMT2D_Theory_and_User_Manual_v2.1_EN.docx` — theory, file formats, parameter reference
  and worked examples (English).
- `docs/FMT2D_Manual_v2.1_CN.pdf` — Chinese edition.

---

## Troubleshooting

| Symptom | Cause / fix |
|---|---|
| `fmt2d: command not found` | build first (`make`), or run through `wsl` on Windows |
| `frechet.in` missing | the inversion requires it; forward modelling does not |
| Rays missing for some stations | phase index in `geom.dat` exceeds the number of defined phases |
| `Error: legs are not continuous` | `enter_iface` of leg *k* does not equal `exit_iface` of leg *k−1* |
| RMS stalls and the line search rejects every step | damping too small or smoothing too weak; see manual Chapter 11 |
| Interface nodes and grid columns mismatch | interface files must contain exactly one node per smesh column |

---

## Citation

If you use FMT2D, please cite:

> Lin, J., Yang, J., *FMT2D: A multi-phase traveltime tomography software for simultaneous
> inversion of velocity and reflector geometry from OBS wide-angle seismic data*,
> Computers & Geosciences (submitted).

Software archive: *[Zenodo DOI to be inserted]*.

---

## License and contact

Released under the *[MIT]* license — see `LICENSE`.

- Jiangnan Lin — linjiangnanlzu@163.com
- Jiawen Yang — yangjiawen24@mails.ucas.ac.cn
