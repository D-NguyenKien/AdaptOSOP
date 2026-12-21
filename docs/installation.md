# Installation

AdaptOSOP is a Python package. It needs **Python 3.10 or newer** and runs on Linux, Windows and macOS. Automated tests run on Linux with Python 3.10–3.13.

## 1. Install from PyPI

A virtual environment is recommended:

```bash
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install adaptosop
```

On Linux, install Gmsh's system libraries first (step 3 below). This installs AdaptOSOP with its required dependencies: NumPy, SciPy, Matplotlib, Gmsh, and PyVista with ImageIO for [viewing results](user-guide/viewing-results.md) (PyVista brings VTK, about 100 MB). The example projects come with the package; copy them into a folder of your own to run and edit them:

```bash
adaptosop examples my_examples
adaptosop run my_examples/bracket_topology_adaptive.json -o results/
```

`adaptosop examples` without a folder prints where the examples are. Extras are installed the same way, e.g. `pip install "adaptosop[pardiso,mcp]"`.

## 2. Install from the source code (development)

For the tests, the Benchmark Hub, the documentation or changes to the code:

```bash
git clone https://github.com/D-NguyenKien/AdaptOSOP.git
cd AdaptOSOP
pip install -e ".[dev]"
```

The `-e` (editable) mode uses the files of the checkout directly; `examples/` is the folder of the examples.

Optional extras:

| Extra | Command | Adds |
|---|---|---|
| `dev` | `pip install -e ".[dev]"` | pytest, to run the test suite |
| `mcp` | `pip install -e ".[mcp]"` | the MCP server for AI agents ([guide](ai-agents-mcp.md)) |
| `docs` | `pip install -e ".[docs]"` | MkDocs, to build this documentation |
| `ipopt` | `pip install -e ".[ipopt]"` | cyipopt, the Python interface of the IPOPT optimizer, for gradient-based topology optimization with several constraints (`method: "ipopt"`) |
| `amg` | `pip install -e ".[amg]"` | pyamg (MIT): algebraic multigrid preconditioner for large models (`solver: {"method": "amg"}`) |
| `petsc` | `pip install -e ".[petsc]"` | petsc4py: PETSc CG + GAMG solver (`"method": "petsc"`); builds PETSc from source when no wheel is available (about 20–30 minutes) |
| `mfem` | `pip install -e ".[mfem]"` | PyMFEM with MPICH (BSD-3-Clause): MFEM as the FEM core of distributed topology optimization ([guide](user-guide/mfem-backend.md)). It brings its own MPI and mpi4py, so install it in a separate environment from `petsc` |

Several extras can be combined, e.g. `pip install "adaptosop[mcp,pardiso]"` from PyPI or `pip install -e ".[dev,mcp]"` in a checkout.

### IPOPT (optional)

[IPOPT](https://github.com/coin-or/Ipopt) is an open-source interior-point optimizer of the COIN-OR project (Eclipse Public License 2.0). AdaptOSOP calls it through `cyipopt`; no IPOPT code is part of AdaptOSOP, which stays under the MIT License. The `ipopt` extra needs the Ipopt library first:

```bash
# Ubuntu / Debian
sudo apt install coinor-libipopt-dev liblapack-dev libblas-dev pkg-config
pip install -e ".[ipopt]"

# any platform with conda (Windows, macOS, Linux): prebuilt Ipopt and cyipopt
conda install -c conda-forge cyipopt
```

Check with `python -c "from adaptosop.opt.gradient import ipopt_available; print(ipopt_available())"`. IPOPT is not required: AdaptOSOP's own `method: "mma"` (Method of Moving Asymptotes) solves the same problems on any mesh size, and is the default for problems with several constraints. `method: "slsqp"` (SciPy) works for small meshes (up to about 2000 elements).

### Solvers for large models (optional)

`pyamg` is a pure-Python package with wheels for all platforms; it makes 3D models above about 1e5 DOF several times faster to solve (see [Finite element analysis](user-guide/analysis.md#solver)). PETSc is heavier to install: with conda, `conda install -c conda-forge petsc4py` gives prebuilt binaries. Check with `python -c "from adaptosop.fem.solver import pyamg_available, petsc_available; print(pyamg_available(), petsc_available())"`.

## 3. System libraries for Gmsh (Linux only)

The Gmsh package from PyPI needs graphics libraries of the operating system, even when it runs without a window, and pip does not install them. On Linux servers, in containers and on CI machines they are usually missing. Install them before the first run:

```bash
# Ubuntu / Debian
sudo apt-get install -y libglu1-mesa libxcursor1 libxinerama1 libxft2 libxrender1 libxfixes3 libgl1

# Fedora / RHEL
sudo dnf install -y mesa-libGLU libXcursor libXinerama libXft libXrender libXfixes mesa-libGL
```

Without them, every command that meshes stops with `libGLU.so.1: cannot open shared object file` (or another missing `lib*.so`), and AdaptOSOP prints these instructions. With conda, `conda install -c conda-forge gmsh python-gmsh` brings Gmsh with its libraries. Windows and macOS need nothing extra.

## 4. Optional: CalculiX

The benchmark `fem_crosscheck_calculix` compares AdaptOSOP with the CalculiX solver. Install `ccx` to enable it (Ubuntu: `sudo apt-get install calculix-ccx`). Without it, that benchmark is skipped.

## 5. Check the installation

```bash
adaptosop about
pip install -e ".[dev]" && pytest -q
```

`adaptosop about` prints the version, author and license. The test suite takes under a minute.

## Viewing results

AdaptOSOP writes `results.vtu` files that open in [ParaView](https://www.paraview.org/) (free). PNG figures are written next to them.
