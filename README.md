# FACIT : Fast and Accurate Collisional Impurity Transport 

References to be cited when using FACIT :

1. Maget P. et al, An analytic model for the collisional transport and poloidal asymmetry distribution of impurities in tokamak plasmas, Plasma Physics and Controlled Fusion 62(10) 105001 (2020). https://doi.org/10.1088%2F1361-6587%2Faba7f9

2. Maget P. et al, Corrigendum : An analytic model for the collisional transport and poloidal asymmetry distribution of impurities in tokamak plasmas, Plasma Physics and Controlled Fusion 64(6) 069501 (2022). https://doi.org/10.1088/1361-6587/ac63e0

3. Fajardo D. et al, Analytical model for collisional impurity transport in tokamaks at arbitrary collisionality, Plasma Phys. Control. Fusion.  https://doi.org/10.1088/1361-6587/ac5b4d

---

## Building the Python Extension (`facitpy`)

```bash
./fortran_src/build_facitpy.sh
```

## Execution Modes (Pure Python, IMAS DD3 & DD4, MUSCLE3)

FACIT is self-sufficient across all four combinations (with/without IMAS, with/without MUSCLE3), using `dd_compat.py` (Python counterpart of `fortran_src/dd_compat.h`) for transparent **IMAS DD 3.42.x and DD 4.x** compatibility:

1. **Pure Python (no IMAS, no MUSCLE3):**
   ```python
   from python_src.facit_runner import run_facit_profiles
   res = run_facit_profiles(x=..., Te=..., Ti=..., Ne=..., Ni=..., Zi=..., Ai=..., q=..., psi=..., R0=6.2, a0=2.0, B0=5.3)
   ```
2. **IMAS IDS (DD 3.42.x or DD 4.x, no MUSCLE3):**
   ```bash
   IMAS_VERSION=4.1.0 python3 python_src/facit_imas.py \
       --in-uri "imas:hdf5?path=./in" --out-uri "imas:hdf5?path=./out" --Aa 184
   # Also works identically with IMAS_VERSION=3.42.0 or --dd-version 3.42.0
   ```
3. **MUSCLE3 Actor + Standalone Workflow (DD 3.42.x or DD 4.x):**
   ```bash
   FACIT_INPUT_URI="imas:hdf5?path=./in" FACIT_OUTPUT_URI="imas:hdf5?path=./out" \
       IMAS_VERSION=4.1.0 ./run_muscle
   # Or run the persistent actor directly inside an external yMMSL workflow:
   M3FLAG=1 python3 python_src/facit_muscle3.py --role actor --dd-version 4.1.0
   ```
4. **Test all 4 modes:**
   ```bash
   pytest -v tests/test_facit.py
   ```

