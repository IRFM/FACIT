"""Pure-Python FACIT interface (requires NO IMAS and NO MUSCLE3).

Loads the f2py-compiled ``facitpy`` extension from ``fortran_src/`` and exposes
:func:`run_facit_profiles` for direct numerical evaluation on NumPy arrays.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path
from typing import Any

import numpy as np

_E_CHARGE = 1.602176634e-19
_M_PROTON = 1.67262192369e-27
_FACITPY_CACHE: Any = None


def find_facitpy_so() -> Path | None:
    """Locate the compiled ``facitpy*.so`` extension inside this FACIT repository."""
    fortran_dir = Path(__file__).resolve().parent.parent / "fortran_src"
    if fortran_dir.is_dir():
        matches = sorted(fortran_dir.glob("facitpy*.so"))
        if matches:
            return matches[0]
    return None


def load_facitpy() -> Any:
    """Import and return the compiled ``facitpy`` Fortran extension module."""
    global _FACITPY_CACHE
    if _FACITPY_CACHE is not None:
        return _FACITPY_CACHE
    so_path = find_facitpy_so()
    if so_path is None:
        raise RuntimeError(
            "FACIT Fortran extension 'facitpy' not found in fortran_src/. "
            "Build it with: ./fortran_src/build_facitpy.sh"
        )
    spec = importlib.util.spec_from_file_location("facitpy", str(so_path))
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load facitpy extension from {so_path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    _FACITPY_CACHE = mod
    return mod


def run_facit_profiles(
    *,
    x: np.ndarray,
    Te: np.ndarray,
    Ti: np.ndarray,
    Ne: np.ndarray,
    Ni: np.ndarray,
    Zi: np.ndarray,
    Ai: np.ndarray,
    q: np.ndarray,
    psi: np.ndarray,
    R0: float,
    a0: float,
    B0: float,
    FV: np.ndarray | None = None,
    Na: np.ndarray | None = None,
    Za: np.ndarray | None = None,
    Machi: np.ndarray | None = None,
    Aa: float = 184.0,
    nth: int = 33,
    pol_asym: bool = True,
    full_geom: bool = False,
    solution: int = 3,
    use_rotation: bool | None = None,
    t_val: float = 0.0,
) -> dict[str, Any]:
    """Run FACIT directly on 1-D radial plasma profiles (pure Python, no IMAS).

    Parameters
    ----------
    x : ndarray, shape (nx,)
        Normalized minor radius / ``rho_tor_norm`` in ``[0, 1]``.
    Te, Ti : ndarray, shape (nx,)
        Electron and main-ion temperatures in **eV**.
    Ne : ndarray, shape (nx,)
        Electron density in m^-3.
    Ni : ndarray, shape (nx, nions) or (nx,)
        Main-ion species density profiles in m^-3.
    Zi : ndarray, shape (nx, nions) or (nions,)
        Main-ion charge state(s).
    Ai : ndarray, shape (nions,)
        Main-ion atomic mass numbers (e.g. ``[2.0, 3.0]`` for D-T).
    q : ndarray, shape (nx,)
        Safety factor profile.
    psi : ndarray, shape (nx,)
        Poloidal flux profile (Wb or Wb/rad).
    R0, a0, B0 : float
        Major radius [m], minor radius [m], toroidal magnetic field on axis [T].
    Aa : float
        Trace impurity atomic mass number (default 184.0 for Tungsten).
    """
    facitpy = load_facitpy()

    x_arr = np.asarray(x, dtype=np.float64).ravel()
    nx = x_arr.size
    if nx < 3:
        raise ValueError(f"FACIT requires at least 3 radial grid points (got {nx}).")

    # Avoid exact x=0 singularity in FACIT analytical expressions
    xn = np.asfortranarray(np.maximum(1e-3, x_arr), dtype=np.float64)
    theta = np.asfortranarray(np.linspace(0.0, 2.0 * np.pi, int(nth), dtype=np.float64))

    Te_f = np.asfortranarray(np.maximum(10.0, np.asarray(Te, dtype=np.float64).ravel()))
    Ti_f = np.asfortranarray(np.maximum(10.0, np.asarray(Ti, dtype=np.float64).ravel()))
    Ne_f = np.asfortranarray(np.maximum(1e17, np.asarray(Ne, dtype=np.float64).ravel()))

    Ni_raw = np.asarray(Ni, dtype=np.float64)
    if Ni_raw.ndim == 1:
        Ni_raw = Ni_raw[:, None]
    nions = Ni_raw.shape[1]
    Ni_f = np.asfortranarray(np.maximum(1e16, Ni_raw))

    Zi_raw = np.asarray(Zi, dtype=np.float64)
    if Zi_raw.ndim == 1:
        Zi_raw = np.tile(Zi_raw[None, :], (nx, 1))
    Zi_f = np.asfortranarray(Zi_raw)
    Ai_f = np.asfortranarray(np.asarray(Ai, dtype=np.float64).ravel())

    Na_f = np.asfortranarray(
        np.maximum(1e10, np.asarray(Na, dtype=np.float64).ravel()) if Na is not None else 1e-5 * Ne_f
    )
    if Za is not None:
        Za_f = np.asfortranarray(np.asarray(Za, dtype=np.float64).ravel())
    else:
        te_kev = Te_f / 1e3
        z_max = 74.0 if Aa > 150.0 else min(54.0, 0.45 * Aa)
        Za_f = np.asfortranarray(np.clip(8.0 + 0.65 * z_max * (te_kev / (te_kev + 2.5)), 2.0, z_max))

    qmag = np.asfortranarray(np.maximum(0.8, np.abs(np.asarray(q, dtype=np.float64).ravel())))
    psi_arr = np.asarray(psi, dtype=np.float64).ravel()
    if psi_arr.size != nx or abs(float(psi_arr[-1] - psi_arr[0])) < 1e-12:
        psi_arr = np.linspace(0.0, 1.0, nx) * (0.5 * abs(B0) * a0**2 / max(float(qmag[-1]), 1.0))
    dpsidx = np.asfortranarray(np.maximum(1e-4, np.abs(np.gradient(psi_arr, xn))))

    R0_f = max(0.3, float(R0))
    a0_f = max(0.05, float(a0))
    B0_f = max(0.1, abs(float(B0)))
    invaspct = max(0.05, min(0.8, a0_f / R0_f))

    FV_f = np.asfortranarray(
        np.abs(np.asarray(FV, dtype=np.float64).ravel()) if FV is not None else np.full(nx, R0_f * B0_f)
    )
    Machi_f = np.asfortranarray(
        np.clip(np.abs(np.asarray(Machi, dtype=np.float64).ravel()), 0.0, 0.8) if Machi is not None else np.zeros(nx)
    )
    rot_flag = bool(np.nanmax(Machi_f) > 0.02) if use_rotation is None else bool(use_rotation)

    gradTi = np.asfortranarray(np.gradient(Ti_f, xn))
    gradNa = np.asfortranarray(np.gradient(Na_f, xn))
    gradNi = np.asfortranarray(np.column_stack([np.gradient(Ni_f[:, j], xn) for j in range(nions)]))

    RV = np.asfortranarray(R0_f * (1.0 + np.outer(xn * invaspct, np.cos(theta))))
    BV = np.asfortranarray(
        np.outer(FV_f, np.ones(int(nth))) / RV * np.sqrt(1.0 + (np.outer(xn * invaspct / qmag, np.ones(int(nth)))) ** 2)
    )
    jacob = np.asfortranarray(np.outer(xn * R0_f, 1.0 / np.maximum(1e-3, 1.0 - invaspct * np.cos(theta))))

    out = facitpy.facit_mod.facit(
        xn,
        theta,
        Za_f,
        float(Aa),
        Zi_f,
        Ai_f,
        Te_f,
        Ti_f,
        Ne_f,
        Ni_f,
        Na_f,
        Machi_f,
        gradTi,
        gradNi,
        gradNa,
        float(invaspct),
        float(B0_f),
        float(R0_f),
        qmag,
        dpsidx,
        FV_f,
        BV,
        RV,
        jacob,
        np.asfortranarray(np.zeros((nx, 2), dtype=np.float64)),
        np.asfortranarray(np.zeros((nx, nions, 2), dtype=np.float64)),
        bool(pol_asym),
        bool(full_geom),
        int(solution),
        rot_flag,
        np.asfortranarray(np.zeros(4, dtype=np.float64)),
    )

    return {
        "backend": "Pure Python (facitpy)",
        "t_val": float(t_val),
        "x": x_arr.copy(),
        "theta": np.asarray(theta, dtype=float),
        "Aa": float(Aa),
        "Za": np.asarray(Za_f, dtype=float),
        "Flux_imp": np.asarray(out[0], dtype=float),
        "Da": np.asarray(out[1], dtype=float),
        "Vconv": np.asarray(out[3], dtype=float),
        "nn": np.asarray(out[5], dtype=float),
        "dmin": np.asarray(out[6], dtype=float),
        "dmaj": np.asarray(out[7], dtype=float),
        "Da_PS": np.asarray(out[20], dtype=float),
        "Da_BP": np.asarray(out[21], dtype=float),
        "Da_CL": np.asarray(out[22], dtype=float),
        "Va_PS": np.asarray(out[29], dtype=float),
        "Va_BP": np.asarray(out[30], dtype=float),
        "Va_CL": np.asarray(out[31], dtype=float),
    }
