"""Self-sufficient FACIT test suite covering all 4 execution combinations:

1. Pure Python (NO IMAS, NO MUSCLE3)
2. IMAS DD 3.42.0 (NO MUSCLE3)
3. IMAS DD 4.x (NO MUSCLE3)
4. IMAS + MUSCLE3 (BOTH DD 3.42.0 AND DD 4.x, verifying bit-exact match with direct IMAS)
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

FACIT_ROOT = Path(__file__).resolve().parent.parent
for _p in (str(FACIT_ROOT), str(FACIT_ROOT / "python_src")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import dd_compat  # noqa: E402
from facit_runner import run_facit_profiles  # noqa: E402


def _make_sample_profiles(nx: int = 21) -> dict[str, np.ndarray | float]:
    x = np.linspace(0.0, 1.0, nx)
    Te = 100.0 + 12e3 * (1.0 - x**2) ** 1.5
    Ti = 100.0 + 10e3 * (1.0 - x**2) ** 1.5
    Ne = 2e19 + 8e19 * (1.0 - x**2)
    Ni = np.column_stack([0.45 * Ne, 0.45 * Ne])
    Zi = np.array([1.0, 1.0])
    Ai = np.array([2.0, 3.0])
    q = 1.1 + 2.6 * x**2
    psi = np.linspace(0.0, 22.0, nx)
    return {
        "x": x, "Te": Te, "Ti": Ti, "Ne": Ne, "Ni": Ni,
        "Zi": Zi, "Ai": Ai, "q": q, "psi": psi,
        "R0": 6.2, "a0": 2.0, "B0": 5.3,
    }


def _make_sample_ids(dd_version: str):
    p = _make_sample_profiles()
    x = p["x"]
    is_dd4 = dd_compat.is_dd4(dd_version)

    eq = dd_compat.make_ids("equilibrium", dd_version=dd_version)
    eq.ids_properties.homogeneous_time = 1
    eq.time = np.array([50.0])
    eq.vacuum_toroidal_field.r0 = float(p["R0"])
    eq.vacuum_toroidal_field.b0 = np.array([float(p["B0"])])
    eq.time_slice.resize(1)
    ts = eq.time_slice[0]
    ts.time = 50.0
    ts.boundary.geometric_axis.r = float(p["R0"])
    ts.boundary.minor_radius = float(p["a0"])
    ts.global_quantities.magnetic_axis.r = float(p["R0"])
    if hasattr(ts.global_quantities.magnetic_axis, "b_field_phi"):
        ts.global_quantities.magnetic_axis.b_field_phi = float(p["B0"])
    elif hasattr(ts.global_quantities.magnetic_axis, "b_field_tor"):
        ts.global_quantities.magnetic_axis.b_field_tor = float(p["B0"])
    ts.profiles_1d.psi = p["psi"].copy()
    ts.profiles_1d.rho_tor_norm = x.copy()
    ts.profiles_1d.q = p["q"].copy()
    ts.profiles_1d.f = np.full_like(x, float(p["R0"]) * float(p["B0"]))

    cp = dd_compat.make_ids("core_profiles", dd_version=dd_version)
    cp.ids_properties.homogeneous_time = 1
    cp.time = np.array([50.0])
    cp.profiles_1d.resize(1)
    p1 = cp.profiles_1d[0]
    p1.time = 50.0
    p1.grid.rho_tor_norm = x.copy()
    p1.grid.psi = p["psi"].copy()
    p1.electrons.temperature = p["Te"].copy()
    p1.electrons.density = p["Ne"].copy()
    p1.t_i_average = p["Ti"].copy()
    p1.ion.resize(2)
    for idx, (lbl, a_v) in enumerate((("D", 2.0), ("T", 3.0))):
        ion = p1.ion[idx]
        dd_compat.set_ion_name(ion, lbl, dd_version=dd_version)
        ion.element.resize(1)
        ion.element[0].a = a_v
        ion.element[0].z_n = 1 if is_dd4 else 1.0
        ion.z_ion = 1.0
        ion.density = p["Ni"][:, idx].copy()
        ion.temperature = p["Ti"].copy()
    return eq, cp


def _resolve_test_dd(dd_major_target: int) -> str | None:
    """Return an available DD version string matching ``dd_major_target`` (3 or 4), else None."""
    try:
        import imas

        if hasattr(imas, "IDSFactory"):
            cand = "3.42.0" if dd_major_target == 3 else "4.0.0"
            try:
                imas.IDSFactory(cand)
                return cand
            except Exception:
                ver_def, maj_def, _ = dd_compat.parse_dd_version(None)
                return ver_def if maj_def == dd_major_target else None
        # EasyBuild IMAS-AL-Python supports one compiled DD per module load
        ver_cur, maj_cur, _ = dd_compat.parse_dd_version(None)
        return ver_cur if maj_cur == dd_major_target else None
    except Exception:
        return None


def test_pure_python_no_imas_no_muscle3():
    """Mode 1: Pure Python FACIT run with zero IMAS and zero MUSCLE3 dependency."""
    p = _make_sample_profiles()
    res = run_facit_profiles(**p, Aa=184.0, t_val=50.0)
    assert res["backend"] == "Pure Python (facitpy)"
    assert res["Da"].shape == (21,)
    assert np.all(np.isfinite(res["Da"])) and np.all(res["Da"] > 0.0)
    assert np.all(np.isfinite(res["Vconv"]))


@pytest.mark.parametrize("dd_major", [3, 4])
def test_imas_direct_dd3_and_dd4(dd_major: int, tmp_path: Path):
    """Modes 2 & 3: Direct IMAS IDS (DD 3.42.x and DD 4.x), without MUSCLE3."""
    imas = pytest.importorskip("imas")
    dd_version = _resolve_test_dd(dd_major)
    if dd_version is None:
        pytest.skip(f"IMAS DD {dd_major}.x not active in this Python environment")

    from facit_imas import run_facit_db, run_facit_ids

    eq, cp = _make_sample_ids(dd_version)
    ct, res = run_facit_ids(eq, cp, time_idx=0, dd_version=dd_version, Aa=184.0)
    assert np.all(np.isfinite(res["Da"])) and np.all(res["Da"] > 0.0)
    assert len(ct.model) == 1
    assert len(ct.model[0].profiles_1d) == 1
    imp = ct.model[0].profiles_1d[0].ion[0]
    np.testing.assert_allclose(np.asarray(imp.particles.d, dtype=float), res["Da"])
    np.testing.assert_allclose(np.asarray(imp.particles.v, dtype=float), res["Vconv"])

    # Also verify IMAS HDF5 DB roundtrip via run_facit_db
    in_uri = f"imas:hdf5?path={tmp_path / 'in'}"
    out_uri = f"imas:hdf5?path={tmp_path / 'out'}"
    (tmp_path / "in").mkdir()
    (tmp_path / "out").mkdir()
    db_in = imas.DBEntry(in_uri, "w")
    try:
        db_in.put(eq)
        db_in.put(cp)
    finally:
        db_in.close()

    res_db = run_facit_db(in_uri, out_uri, time_val=50.0, dd_version=dd_version, Aa=184.0)
    np.testing.assert_allclose(res_db["Da"], res["Da"], rtol=1e-12)


@pytest.mark.parametrize("dd_major", [3, 4])
def test_imas_muscle3_dd3_and_dd4(dd_major: int):
    """Mode 4: Real MUSCLE3 binary IMAS IDS coupling (DD 3.42.x and DD 4.x)."""
    pytest.importorskip("imas")
    pytest.importorskip("libmuscle")
    pytest.importorskip("ymmsl")
    dd_version = _resolve_test_dd(dd_major)
    if dd_version is None:
        pytest.skip(f"IMAS DD {dd_major}.x not active in this Python environment")

    from facit_imas import run_facit_ids
    from facit_muscle3 import run_facit_ids_via_muscle3

    eq, cp = _make_sample_ids(dd_version)
    _, res_direct = run_facit_ids(eq, cp, time_idx=0, dd_version=dd_version, Aa=184.0)
    ct_m3, res_m3 = run_facit_ids_via_muscle3(eq, cp, time_idx=0, dd_version=dd_version, Aa=184.0)

    assert "MUSCLE3" in res_m3["backend"]
    np.testing.assert_allclose(res_m3["Da"], res_direct["Da"], rtol=1e-12)
    np.testing.assert_allclose(res_m3["Vconv"], res_direct["Vconv"], rtol=1e-12)
    np.testing.assert_allclose(
        np.asarray(ct_m3.model[0].profiles_1d[0].ion[0].particles.d, dtype=float),
        res_direct["Da"],
        rtol=1e-12,
    )
