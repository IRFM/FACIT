# FACIT : Fast and Accurate Collisional Impurity Transport 

References to be cited when using FACIT :

1. Maget P. et al, An analytic model for the collisional transport and poloidal asymmetry distribution of impurities in tokamak plasmas, Plasma Physics and Controlled Fusion 62(10) 105001 (2020). https://doi.org/10.1088%2F1361-6587%2Faba7f9

2. Maget P. et al, Corrigendum : An analytic model for the collisional transport and poloidal asymmetry distribution of impurities in tokamak plasmas, Plasma Physics and Controlled Fusion 64(6) 069501 (2022). https://doi.org/10.1088/1361-6587/ac63e0

3. Fajardo D. et al, Analytical model for collisional impurity transport in tokamaks at arbitrary collisionality, Plasma Phys. Control. Fusion.  https://doi.org/10.1088/1361-6587/ac5b4d

---

## Repository Architecture

- **Fortran solver (`fortran_src/`):**
  - `constants.f90`, `facit_mi.f90` — actively maintained **multi-ion** collisional impurity transport & poloidal asymmetry kernel (`develop` branch), compiled into `facitpy_mi*.so` via `f2py` (**default kernel**).
  - `facit.f90` — legacy single-ion kernel compiled into `facitpy*.so` for optional comparison (`<kernel>single_ion</kernel>`).
  - `build_facitpy.sh` — portable `gfortran`/`ifx` + `f2py` build script (builds both `facitpy_mi*.so` and `facitpy*.so`; auto-detects FlexiBLAS/MKL/LAPACK and NumPy 1 distutils vs NumPy 2 meson).
  - `dd_compat.h` — Fortran/fpp IMAS DD 3.42.x vs DD 4.x compatibility macros.
- **IMAS DD3/DD4 compatibility (`dd_compat.py`):**
  - Python counterpart of `fortran_src/dd_compat.h` (handles `b_field_phi`/`b_field_tor`, `psi_magnetic_axis`/`psi_axis`, `ion.name`/`label`, `element.z_n` `int` in DD4 vs `float` in DD3, `grid_v`, `to_running_dd`, `get_slice`, and both `imas-python` & `IMAS-AL-Python`).
  - Uses lazy IMAS imports so pure-Python users do not need IMAS installed.
- **Python interfaces (`python_src/`):**
  - `facit_runner.py` — pure-Python interface (`run_facit_profiles`), **no IMAS and no MUSCLE3 required** (defaults to `kernel="multi_ion"` using `facit_mi.f90`; optional `kernel="single_ion"`).
  - `facit_imas.py` — strict IMAS actor interface: takes **only** `(equilibrium, core_profiles, code_parameters)` and returns **only** `core_transport` IDS (plus HDF5/DB CLI `run_facit_db`), **supports DD 3.42.x & DD 4.x without MUSCLE3**.
  - `facit_muscle3.py` — persistent MUSCLE3 actor (`FacitMuscle3Actor`, `M3FLAG=1`), workflow component, and `run_facit_ids_via_muscle3` helper exchanging **only serialized IDSs + XML `code_parameters`**.
- **XML code parameters:** `input/input_facit.xml` (`kernel`, `Aa`, `nth`, `pol_asym`, `pol_asym_in`, `full_geom`, `use_rotation`).
- **MUSCLE3 standalone workflow:** `coupling.ymmsl` and `./run_muscle`.
- **Self-contained test suite:** `tests/test_facit.py`.

---

## IMAS Actor Contract: Input & Output IDSs + XML `code_parameters` (DD 3.42.x & DD 4.x)

In IMAS and MUSCLE3 modes, FACIT strictly exchanges **only IMAS IDSs and the XML `code_parameters` file (`input/input_facit.xml`)** — zero side-channel arguments or non-IDS data:

```python
core_transport = run_facit_ids(equilibrium, core_profiles, code_parameters="input/input_facit.xml")
```

### Inputs
| Input | Type | Fields / Parameters | Notes (DD 3.42 vs DD 4) |
|---|---|---|---|
| **`equilibrium`** | IMAS IDS | `time`, `vacuum_toroidal_field.b0`, `time_slice[*].boundary.{geometric_axis.r, minor_radius}`, `time_slice[*].global_quantities.magnetic_axis.{r, b_field_phi}`, `time_slice[*].profiles_1d.{rho_tor_norm, psi, q, f}` | `b_field_phi` (DD ≥ 3.42; fallback `b_field_tor` for DD < 3.42) |
| **`core_profiles`** | IMAS IDS | `time`, `profiles_1d[0].time`, `profiles_1d[0].grid.rho_tor_norm`, `profiles_1d[0].electrons.{temperature, density}`, `profiles_1d[0].t_i_average`, `profiles_1d[0].ion[*].{density \| density_thermal, temperature, z_ion, element[0].{a, z_n}, velocity.toroidal}` | `ion.name` (DD ≥ 3.42; fallback `ion.label`); `Te`/`Ti` in eV, `Ne`/`Ni` in $\text{m}^{-3}$ |
| **`code_parameters`** | XML file/string (`input/input_facit.xml`) | `<kernel>` (`multi_ion` default / `single_ion`), `<Aa>`, `<nth>`, `<pol_asym>`, `<pol_asym_in>`, `<full_geom>`, `<use_rotation>` | Passed via `--code-parameters` (CLI) or `facit.code_parameters` (`coupling.ymmsl`); `facit_mi` fixes `solution = 2` internally |

### Output
| Output | Type | Fields written | Notes (DD 3.42 vs DD 4) |
|---|---|---|---|
| **`core_transport`** | IMAS IDS | `ids_properties.{homogeneous_time, comment}`, `code.{name, repository, parameters}`, `time`, and **4 neoclassical models**:<br>• `model[0]`: Total FACIT (`Da`, `Vconv`, `Flux_imp`)<br>• `model[1]`: `FACIT_PS` (`Da_PS`, `Va_PS`)<br>• `model[2]`: `FACIT_BP` (`Da_BP`, `Va_BP`)<br>• `model[3]`: `FACIT_CL` (`Da_CL`, `Va_CL`)<br>Each model populates `profiles_1d[0].{time, grid_d, grid_v, grid_flux}` and `ion[0].{name, element[0].{a, z_n}, z_ion_1d, particles.{d, v, flux}}`. | `grid_v` populated in DD 4; `element[0].z_n` is `INT_0D` in DD 4 and `FLT_0D` in DD 3; `ion.name` in DD ≥ 3.42 (`ion.label` in DD < 3.42) |

*(In MUSCLE3 mode, these exact serialized IDSs flow over ports `F_INIT: [equilibrium_in, core_profiles_in]` → `O_F: [core_transport_out]` with `facit.code_parameters: '../../../../input/input_facit.xml'` as declared in `coupling.ymmsl`.)*

---

## 1. Environment & Building `facitpy`

FACIT works on standard Linux/macOS Python 3.10+ environments (`numpy`, `gfortran`, `blas`/`lapack`) as well as on ITER SDCC:

```bash
# On ITER SDCC — choose DD 4.1.0 or DD 3.42.0 (omit for pure Python without IMAS):
module purge
module load IMAS-AL-Python/5.4.0-foss-2023b-DD-4.1.0
# or for DD 3.42.0:
# module load IMAS-AL-Python/5.4.0-foss-2023b-DD-3.42.0

# On any Linux/macOS machine with open-source pip packages (optional):
# pip install imas-python muscle3 ymmsl

# Build the Fortran f2py extension (once):
./fortran_src/build_facitpy.sh
```

---

## 2. Standalone Execution Modes

### A. Pure Python (without IMAS, without MUSCLE3)
No IMAS or MUSCLE3 packages are required:
```bash
python3 -c '
import sys, numpy as np
sys.path.insert(0, "python_src")
from facit_runner import run_facit_profiles

x = np.linspace(0.0, 1.0, 21)
res = run_facit_profiles(
    x=x,
    Te=100.0 + 12e3 * (1.0 - x**2),
    Ti=100.0 + 10e3 * (1.0 - x**2),
    Ne=2e19 + 8e19 * (1.0 - x**2),
    Ni=0.85 * (2e19 + 8e19 * (1.0 - x**2)),
    Zi=np.array([1.0]),
    Ai=np.array([2.0]),
    q=1.1 + 2.5 * x**2,
    psi=np.linspace(0.0, 20.0, 21),
    R0=6.2, a0=2.0, B0=5.3, Aa=184.0,
)
print("Da [m^2/s]:", res["Da"][::5])
print("Vconv [m/s]:", res["Vconv"][::5])
'
```

### B. Standalone IMAS (DD 3.42.x or DD 4.x, without MUSCLE3)
Load an IMAS DD 4 or DD 3.42 environment (or install `imas-python`), then run `python_src/facit_imas.py`:
```bash
# Example with IMAS DD 4.1.0 (works identically with DD 3.42.0):
module purge
module load IMAS-AL-Python/5.4.0-foss-2023b-DD-4.1.0   # or DD-3.42.0

python3 python_src/facit_imas.py \
    --in-uri "imas:hdf5?path=/path/to/input_db" \
    --out-uri "imas:hdf5?path=/path/to/output_db" \
    --time 50.0 \
    --code-parameters input/input_facit.xml
```
*(When using multi-DD `imas-python`, pass `--dd-version 3.42.0` or `--dd-version 4.1.0`, or set `IMAS_VERSION`.)*

In-memory Python API (strictly takes IDSs + XML `code_parameters` and returns ONLY the `core_transport` IDS):
```python
from python_src.facit_imas import run_facit_ids
core_transport = run_facit_ids(equilibrium, core_profiles, code_parameters="input/input_facit.xml")
```

### C. Standalone IMAS with MUSCLE3 (DD 3.42.x or DD 4.x)
Run the full 2-component `workflow` ↔ `facit` MUSCLE3 simulation via `coupling.ymmsl` and `./run_muscle`:
```bash
module purge
module load IMAS-AL-Python/5.4.0-foss-2023b-DD-4.1.0   # or DD-3.42.0

FACIT_INPUT_URI="imas:hdf5?path=/path/to/input_db" \
FACIT_OUTPUT_URI="imas:hdf5?path=/path/to/output_db" \
FACIT_TIME=50.0 \
./run_muscle
```
Or launch only the persistent MUSCLE3 actor for coupling inside an external yMMSL workflow (ports `f_init: [equilibrium_in, core_profiles_in]`, `o_f: [core_transport_out]`):
```bash
M3FLAG=1 python3 python_src/facit_muscle3.py --role actor --code-parameters input/input_facit.xml
```

---

## 3. Testing All Modes (`tests/test_facit.py`)

```bash
# 1. Pure Python only (no IMAS, no MUSCLE3):
pytest -v tests/test_facit.py -k pure_python

# 2. IMAS DD 4.1.0 (Pure Python + Direct IMAS + IMAS HDF5 DB + MUSCLE3):
module purge
module load IMAS-AL-Python/5.4.0-foss-2023b-DD-4.1.0
python3 -m pytest -p no:dash -v tests/test_facit.py

# 3. IMAS DD 3.42.0 (Pure Python + Direct IMAS + IMAS HDF5 DB + MUSCLE3):
module purge
module load IMAS-AL-Python/5.4.0-foss-2023b-DD-3.42.0
python3 -m pytest -p no:dash -v tests/test_facit.py
```
*(Add `-k "not muscle3"` to test IMAS without MUSCLE3, or `-k muscle3` to test only MUSCLE3.)*

