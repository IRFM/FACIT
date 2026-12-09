"""Self-sufficient IMAS IDS interface for FACIT (supports BOTH DD 3.42.x and DD 4.x).

Uses FACIT's own ``dd_compat.py`` (Python counterpart of ``fortran_src/dd_compat.h``)
and ``facit_runner.py`` — requires NO METIS dependency and NO MUSCLE3 dependency.

Can be used:
1. Directly in Python on in-memory IDSs::

       from facit_imas import run_facit_ids
       core_transport, res = run_facit_ids(eq_ids, cp_ids, time_idx=0, dd_version="4.1.0")

2. As a standalone IMAS DB CLI driver::

       python3 python_src/facit_imas.py \\
           --in-uri "imas:hdf5?path=/path/to/in" \\
           --out-uri "imas:hdf5?path=/path/to/out" \\
           --dd-version 4.1.0 --Aa 184
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any

import numpy as np

# Ensure FACIT root (for dd_compat.py) and python_src (for facit_runner.py) are importable
_THIS_DIR = Path(__file__).resolve().parent
_FACIT_ROOT = _THIS_DIR.parent
for _p in (str(_FACIT_ROOT), str(_THIS_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import dd_compat  # noqa: E402
from facit_runner import run_facit_profiles  # noqa: E402

_E_CHARGE = 1.602176634e-19
_M_PROTON = 1.67262192369e-27


def _safe_1d(obj: Any, attr: str, fallback: np.ndarray) -> np.ndarray:
    try:
        val = getattr(obj, attr)
        arr = np.asarray(val, dtype=float).ravel()
        if arr.size > 0 and np.all(np.isfinite(arr)):
            return arr
    except Exception:
        pass
    return fallback.copy()


def _safe_scalar(obj: Any, path: str, default: float) -> float:
    cur = obj
    for part in path.split("."):
        cur = getattr(cur, part, None)
        if cur is None:
            return default
    try:
        v = float(cur)
        if np.isfinite(v) and abs(v) < 1e20:
            return v
    except Exception:
        pass
    return default


def run_facit_ids(
    equilibrium: Any,
    core_profiles: Any,
    *,
    time_idx: int = 0,
    dd_version: str | None = None,
    Aa: float = 184.0,
    nth: int = 33,
) -> tuple[Any, dict[str, Any]]:
    """Run FACIT on IMAS ``equilibrium`` + ``core_profiles`` IDSs (DD 3.x or DD 4.x).

    Returns ``(core_transport_ids, result_dict)``.
    """
    ver_str, major, _ = dd_compat.parse_dd_version(dd_version)
    is_dd4 = major >= 4

    # Select requested time slice cleanly
    n_cp = len(core_profiles.profiles_1d)
    if n_cp == 0:
        raise ValueError("core_profiles.profiles_1d is empty.")
    ti_cp = max(0, min(int(time_idx), n_cp - 1))
    p1 = core_profiles.profiles_1d[ti_cp]
    t_cp = _safe_scalar(p1, "time", float(core_profiles.time[ti_cp]) if len(core_profiles.time) > ti_cp else 0.0)

    n_eq = len(equilibrium.time_slice)
    if n_eq == 0:
        raise ValueError("equilibrium.time_slice is empty.")
    eq_times = np.asarray(getattr(equilibrium, "time", np.arange(n_eq, dtype=float)), dtype=float).ravel()
    ti_eq = int(np.argmin(np.abs(eq_times - t_cp))) if eq_times.size == n_eq else min(ti_cp, n_eq - 1)
    eq_ts = equilibrium.time_slice[ti_eq]

    # Radial grid & core profiles
    xli = _safe_1d(p1.grid, "rho_tor_norm", np.linspace(0.0, 1.0, 21))
    nx = xli.size
    Te = np.maximum(10.0, _safe_1d(p1.electrons, "temperature", np.full(nx, 3e3)))
    Ne = np.maximum(1e17, _safe_1d(p1.electrons, "density", np.full(nx, 5e19)))

    # Ion temperature & main-ion species
    Ti_avg = _safe_1d(p1, "t_i_average", Te)
    ion_dens: list[np.ndarray] = []
    ion_z: list[np.ndarray] = []
    ion_a: list[float] = []
    for ion in getattr(p1, "ion", []):
        ni_arr = _safe_1d(ion, "density", np.array([]))
        if ni_arr.size != nx:
            ni_arr = _safe_1d(ion, "density_thermal", np.array([]))
        if ni_arr.size != nx or float(np.nanmax(ni_arr)) <= 0.0:
            continue
        a_val = _safe_scalar(ion.element[0], "a", 2.0) if len(getattr(ion, "element", [])) > 0 else 2.0
        z_val = _safe_scalar(ion, "z_ion", _safe_scalar(ion.element[0], "z_n", 1.0) if len(getattr(ion, "element", [])) > 0 else 1.0)
        if z_val <= 0.0 or z_val > 20.0:
            continue
        ion_dens.append(np.maximum(1e16, ni_arr))
        ion_z.append(np.full(nx, max(1.0, z_val)))
        ion_a.append(max(1.0, a_val))
        if Ti_avg is Te:
            ti_cand = _safe_1d(ion, "temperature", np.array([]))
            if ti_cand.size == nx:
                Ti_avg = ti_cand

    if not ion_dens:
        ion_dens = [np.maximum(1e17, 0.85 * Ne)]
        ion_z = [np.ones(nx)]
        ion_a = [2.0]

    Ti = np.maximum(10.0, Ti_avg)
    Ni = np.column_stack(ion_dens)
    Zi = np.column_stack(ion_z)
    Ai = np.array(ion_a, dtype=float)

    # Equilibrium geometry & profiles (DD3 & DD4 via dd_compat)
    R0 = max(0.3, _safe_scalar(eq_ts, "boundary.geometric_axis.r", _safe_scalar(eq_ts, "global_quantities.magnetic_axis.r", 6.2)))
    a0 = max(0.05, _safe_scalar(eq_ts, "boundary.minor_radius", 0.3 * R0))
    b_axis = dd_compat.get_b_field_phi_axis(eq_ts)
    if b_axis is None:
        b_axis = _safe_scalar(equilibrium, "vacuum_toroidal_field.b0", 5.3)
        if abs(b_axis) < 1e-3:
            b_arr = np.asarray(getattr(equilibrium.vacuum_toroidal_field, "b0", [5.3]), dtype=float).ravel()
            b_axis = float(b_arr[min(ti_eq, b_arr.size - 1)]) if b_arr.size else 5.3
    B0 = max(0.1, abs(float(b_axis)))

    eq_p1 = eq_ts.profiles_1d
    eq_x = _safe_1d(eq_p1, "rho_tor_norm", np.linspace(0.0, 1.0, max(nx, len(getattr(eq_p1, "psi", [])) or nx)))
    eq_q = np.abs(_safe_1d(eq_p1, "q", np.full(eq_x.size, 2.0)))
    eq_psi = _safe_1d(eq_p1, "psi", np.linspace(0.0, 1.0, eq_x.size))
    eq_f = np.abs(_safe_1d(eq_p1, "f", np.full(eq_x.size, R0 * B0)))

    qmag = np.maximum(0.8, np.interp(xli, eq_x, eq_q))
    psi = np.interp(xli, eq_x, eq_psi)
    FV = np.interp(xli, eq_x, eq_f)

    # Optional toroidal rotation -> Mach number
    Machi = np.zeros(nx)
    if len(getattr(p1, "ion", [])) > 0 and hasattr(p1.ion[0], "velocity"):
        vtor = _safe_1d(p1.ion[0].velocity, "toroidal", np.zeros(nx))
        if vtor.size == nx:
            vth = np.sqrt(2.0 * _E_CHARGE * Ti / (ion_a[0] * _M_PROTON))
            Machi = np.clip(np.abs(vtor) / np.maximum(vth, 1e3), 0.0, 0.8)

    res = run_facit_profiles(
        x=xli,
        Te=Te,
        Ti=Ti,
        Ne=Ne,
        Ni=Ni,
        Zi=Zi,
        Ai=Ai,
        q=qmag,
        psi=psi,
        R0=R0,
        a0=a0,
        B0=B0,
        FV=FV,
        Machi=Machi,
        Aa=Aa,
        nth=nth,
        t_val=t_cp,
    )

    # Populate IMAS core_transport IDS (DD 3.42.x or DD 4.x via dd_compat)
    ct = dd_compat.make_ids("core_transport", dd_version=ver_str)
    ct.ids_properties.homogeneous_time = 1
    ct.ids_properties.comment = f"FACIT collisional impurity transport (DD {ver_str or 'default'})"
    ct.code.name = "FACIT"
    ct.code.repository = "https://github.com/IRFM/FACIT"
    ct.time = np.array([t_cp], dtype=float)

    ct.model.resize(1)
    model = ct.model[0]
    model.identifier.name = "neoclassical"
    model.identifier.index = 1
    model.identifier.description = "FACIT collisional impurity transport"
    model.flux_multiplier = 0.0
    model.profiles_1d.resize(1)
    mp1 = model.profiles_1d[0]
    mp1.time = t_cp

    mp1.grid_d.rho_tor_norm = xli.copy()
    mp1.grid_d.psi = psi.copy()
    if hasattr(mp1, "grid_v"):
        mp1.grid_v.rho_tor_norm = xli.copy()
        mp1.grid_v.psi = psi.copy()
    mp1.grid_flux.rho_tor_norm = xli.copy()
    mp1.grid_flux.psi = psi.copy()

    mp1.ion.resize(1)
    imp = mp1.ion[0]
    imp_label = "W" if Aa > 150.0 else f"Imp(A={int(round(Aa))})"
    dd_compat.set_ion_name(imp, imp_label, dd_version=ver_str)
    z_max = 74.0 if Aa > 150.0 else min(54.0, 0.45 * Aa)
    imp.element.resize(1)
    imp.element[0].a = float(Aa)
    imp.element[0].z_n = dd_compat.z_n_value(z_max, dd_version=ver_str)
    imp.particles.d = res["Da"].copy()
    imp.particles.v = res["Vconv"].copy()
    imp.particles.flux = res["Flux_imp"].copy()

    res["backend"] = f"IMAS IDS (DD {ver_str or ('4' if is_dd4 else '3')})"
    res["dd_version"] = ver_str or ("4" if is_dd4 else "3")
    return ct, res


def run_facit_db(
    in_uri: str,
    out_uri: str,
    *,
    time_val: float | None = None,
    dd_version: str | None = None,
    Aa: float = 184.0,
) -> dict[str, Any]:
    """Read ``equilibrium`` + ``core_profiles`` from ``in_uri``, write ``core_transport`` to ``out_uri``."""
    import imas

    ver_str, _, _ = dd_compat.parse_dd_version(dd_version)
    db_in = imas.DBEntry(in_uri, "r")
    try:
        if time_val is not None:
            eq = dd_compat.get_slice(db_in, "equilibrium", float(time_val), dd_version=ver_str)
            cp = dd_compat.get_slice(db_in, "core_profiles", float(time_val), dd_version=ver_str)
            ti = 0
        else:
            eq = dd_compat.to_running_dd(db_in.get("equilibrium"), dd_version=ver_str)
            cp = dd_compat.to_running_dd(db_in.get("core_profiles"), dd_version=ver_str)
            ti = 0
    finally:
        db_in.close()

    if eq is None or cp is None:
        raise RuntimeError(f"Could not read equilibrium/core_profiles from {in_uri}")

    ct, res = run_facit_ids(eq, cp, time_idx=ti, dd_version=ver_str, Aa=Aa)
    db_out = imas.DBEntry(out_uri, "w")
    try:
        db_out.put(ct)
    finally:
        db_out.close()
    return res


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="FACIT standalone IMAS driver (DD 3.42.x & DD 4.x).")
    parser.add_argument("--in-uri", required=True, help="Input IMAS URI (e.g. imas:hdf5?path=./in)")
    parser.add_argument("--out-uri", required=True, help="Output IMAS URI (e.g. imas:hdf5?path=./out)")
    parser.add_argument("--time", type=float, default=None, help="Optional time slice [s]")
    parser.add_argument("--dd-version", default=None, help="Target IMAS DD version (default: $IMAS_VERSION)")
    parser.add_argument("--Aa", type=float, default=184.0, help="Impurity atomic mass number (default: 184 for W)")
    args = parser.parse_args(argv)
    res = run_facit_db(args.in_uri, args.out_uri, time_val=args.time, dd_version=args.dd_version, Aa=args.Aa)
    print(
        f"FACIT IMAS ({res['backend']}) OK at t={res['t_val']:.2f}s | "
        f"Da=[{res['Da'].min():.3e}, {res['Da'].max():.3e}] m^2/s | "
        f"V=[{res['Vconv'].min():.3e}, {res['Vconv'].max():.3e}] m/s"
    )


if __name__ == "__main__":
    main()
