# # PIC2: Lu-177 small-scale dosimetry on a voxel geometry

Monte Carlo dosimetry of Lu-177 with [OpenTOPAS](https://github.com/OpenTOPAS/OpenTOPAS) on a 11 x 14 x 3 voxel lattice
(49.5 x 49.5 x 10 µm voxels in water). Two source distributions are simulated, **homogeneous** and **heterogeneous**
(emission weights taken from an autoradiography map), and the dose per decay is scored in the central slice.

`main.ipynb` runs the whole workflow: it generates the TOPAS parameter files, runs the simulations, and analyses the
results (dose heatmaps, relative uncertainty maps, ROI profiles, homogeneous vs heterogeneous comparison, optional MIRD
comparison and independent-seed study).

## Project structure

```
PIC2/
├── main.ipynb                 # full workflow: generate -> run -> analyse
├── pyproject.toml             # Python dependencies
├── uv.lock                    # created by `uv sync`
├── src/
│   ├── __init__.py
│   ├── make_lu177_params.py   # writes the TOPAS parameter files
│   ├── topas_dosemap.py       # DoseMap class: load, analyse, plot, compare
│   ├── Lu177_homogeneous.txt  # generated parameter file
│   └── Lu177_heterogeneous.txt# generated parameter file
├── results/                   # TOPAS CSV output and summary tables (generated)
└── figures/                   # saved plots (generated)
```

## Setup

### 1. Python environment

Install [uv](https://docs.astral.sh/uv/), then from the project root:

```bash
uv sync
```

This creates `.venv/` and installs everything listed in `pyproject.toml`. In VS Code, select the `.venv` interpreter as
the kernel of `main.ipynb`. To work from a terminal instead:

```bash
source .venv/bin/activate
jupyter lab
```

### 2. OpenTOPAS

The simulations need a working OpenTOPAS installation (which itself needs Geant4):

- Repository: <https://github.com/OpenTOPAS/OpenTOPAS>
- Documentation: <https://opentopas.readthedocs.io>
- Install guides: [macOS](https://www.github.com/OpenTOPAS/OpenTOPAS/blob/master/OpenTOPAS_quickStart_forMacOS.md),
  [Debian](https://opentopas.readthedocs.io/en/latest/getting-started/Debian.html),
  [Windows (WSL)](https://opentopas.readthedocs.io/en/latest/getting-started/WSL.html)

The notebook expects OpenTOPAS in `~/Applications/TOPAS/OpenTOPAS-install` and the Geant4 data in
`~/Applications/GEANT4/G4DATA`. If yours are elsewhere, edit the paths in the "Run TOPAS" cell of `main.ipynb`.

## Usage

Open `main.ipynb` and run the cells from the top. The run configuration (number of decays, seed) is in the setup cell.
A simulation is only started if its result CSV does not exist yet; set `FORCE_RERUN = True` to redo it.
