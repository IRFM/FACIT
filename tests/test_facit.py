"""Self-sufficient FACIT test suite covering all 4 execution combinations:

1. Pure Python (NO IMAS, NO MUSCLE3)
2. IMAS DD 3.42.x (NO MUSCLE3) — strictly IDSs + XML code_parameters -> core_transport IDS
3. IMAS DD 4.x (NO MUSCLE3) — strictly IDSs + XML code_parameters -> core_transport IDS
4. IMAS + MUSCLE3 (BOTH DD 3.42.x AND DD 4.x, strictly IDSs + XML code_parameters, bit-exact match)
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


def _total(ct, field: str) -> np.ndarray:
    return np.sum([np.asarray(getattr(m.profiles_1d[0].ion[0].particles, field), float) for m in ct.model], axis=0)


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

    equilibrium = dd_compat.make_ids("equilibrium", dd_version=dd_version)
    equilibrium.ids_properties.homogeneous_time = 1
    equilibrium.time = np.array([50.0])
    equilibrium.vacuum_toroidal_field.r0 = float(p["R0"])
    equilibrium.vacuum_toroidal_field.b0 = np.array([float(p["B0"])])
    equilibrium.time_slice.resize(1)
    equilibrium_slice = equilibrium.time_slice[0]
    equilibrium_slice.time = 50.0
    equilibrium_slice.boundary.geometric_axis.r = float(p["R0"])
    equilibrium_slice.boundary.minor_radius = float(p["a0"])
    equilibrium_slice.global_quantities.magnetic_axis.r = float(p["R0"])
    if hasattr(equilibrium_slice.global_quantities.magnetic_axis, "b_field_phi"):
        equilibrium_slice.global_quantities.magnetic_axis.b_field_phi = float(p["B0"])
    elif hasattr(equilibrium_slice.global_quantities.magnetic_axis, "b_field_tor"):
        equilibrium_slice.global_quantities.magnetic_axis.b_field_tor = float(p["B0"])
    equilibrium_slice.profiles_1d.psi = p["psi"].copy()
    equilibrium_slice.profiles_1d.rho_tor_norm = x.copy()
    equilibrium_slice.profiles_1d.q = p["q"].copy()
    equilibrium_slice.profiles_1d.f = np.full_like(x, float(p["R0"]) * float(p["B0"]))

    core_profiles = dd_compat.make_ids("core_profiles", dd_version=dd_version)
    core_profiles.ids_properties.homogeneous_time = 1
    core_profiles.time = np.array([50.0])
    core_profiles.profiles_1d.resize(1)
    profiles_1d = core_profiles.profiles_1d[0]
    profiles_1d.time = 50.0
    profiles_1d.grid.rho_tor_norm = x.copy()
    profiles_1d.grid.psi = p["psi"].copy()
    profiles_1d.electrons.temperature = p["Te"].copy()
    profiles_1d.electrons.density = p["Ne"].copy()
    profiles_1d.t_i_average = p["Ti"].copy()
    profiles_1d.ion.resize(2)
    for idx, (lbl, a_v) in enumerate((("D", 2.0), ("T", 3.0))):
        ion = profiles_1d.ion[idx]
        dd_compat.set_ion_name(ion, lbl, dd_version=dd_version)
        ion.element.resize(1)
        ion.element[0].a = a_v
        ion.element[0].z_n = 1 if is_dd4 else 1.0
        ion.z_ion = 1.0
        ion.density = p["Ni"][:, idx].copy()
        ion.temperature = p["Ti"].copy()
    return equilibrium, core_profiles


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
        ver_cur, maj_cur, _ = dd_compat.parse_dd_version(None)
        return ver_cur if maj_cur == dd_major_target else None
    except Exception:
        return None


def test_pure_python_no_imas_no_muscle3():
    """Mode 1: Pure Python FACIT run (multi-ion facit_mi default + legacy single-ion)."""
    p = _make_sample_profiles()
    res_mi = run_facit_profiles(**p, Aa=184.0, t_val=50.0)
    assert res_mi["kernel"] == "multi_ion"
    assert res_mi["Da"].shape == (21,)
    assert np.all(np.isfinite(res_mi["Da"])) and np.all(res_mi["Da"] > 0.0)
    assert np.all(np.isfinite(res_mi["Vconv"]))
    for res in (res_mi, run_facit_profiles(**p, Aa=184.0, t_val=50.0, kernel="single_ion")):
        for tot, comp in (("Da", "Da"), ("Vconv", "Va"), ("Flux_imp", "Flux")):
            np.testing.assert_allclose(
                sum(res[f"{comp}_{k}"] for k in ("PS", "BP", "CL")), res[tot],
                rtol=1e-10, atol=1e-12 * np.max(np.abs(res[tot])),
            )

    # Optional legacy single-ion kernel
    res_legacy = run_facit_profiles(**p, Aa=184.0, t_val=50.0, kernel="single_ion")
    assert res_legacy["kernel"] == "single_ion"
    assert res_legacy["Da"].shape == (21,)
    assert np.all(np.isfinite(res_legacy["Da"])) and np.all(res_legacy["Da"] > 0.0)


@pytest.mark.parametrize("dd_major", [3, 4])
def test_imas_direct_dd3_and_dd4(dd_major: int, tmp_path: Path):
    """Modes 2 & 3: Direct IMAS IDS (DD 3.42.x and DD 4.x), strictly IDSs + XML code_parameters."""
    imas = pytest.importorskip("imas")
    dd_version = _resolve_test_dd(dd_major)
    if dd_version is None:
        pytest.skip(f"IMAS DD {dd_major}.x not active in this Python environment")

    from facit_imas import DEFAULT_CODE_PARAMETERS_PATH, run_facit_db, run_facit_ids

    equilibrium, core_profiles = _make_sample_ids(dd_version)
    core_transport = run_facit_ids(equilibrium, core_profiles, code_parameters=DEFAULT_CODE_PARAMETERS_PATH)
    # Strictly returns ONLY core_transport IDS with three neoclassical models (PS, BP, CL)
    assert str(core_transport.code.name) == "FACIT_MI"
    assert len(core_transport.model) == 3
    assert [int(m.identifier.index) for m in core_transport.model] == [5, 5, 5]
    assert "<parameters>" in str(core_transport.code.parameters)
    da = _total(core_transport, "d")
    va = _total(core_transport, "v")
    assert np.all(np.isfinite(_total(core_transport, "flux")))
    assert da.shape == (21,) and np.all(np.isfinite(da)) and np.all(da > 0.0)
    assert va.shape == (21,) and np.all(np.isfinite(va))

    # Optional legacy single_ion selection via XML code_parameters
    xml_legacy = "<parameters><kernel>single_ion</kernel><Aa>184.0</Aa></parameters>"
    core_transport_legacy = run_facit_ids(equilibrium, core_profiles, code_parameters=xml_legacy)
    assert str(core_transport_legacy.code.name) == "FACIT"
    assert len(core_transport_legacy.model) == 3

    # Also verify IMAS HDF5 DB roundtrip via run_facit_db
    in_uri = f"imas:hdf5?path={tmp_path / 'in'}"
    out_uri = f"imas:hdf5?path={tmp_path / 'out'}"
    (tmp_path / "in").mkdir()
    (tmp_path / "out").mkdir()
    db_in = imas.DBEntry(in_uri, "w")
    try:
        db_in.put(equilibrium)
        db_in.put(core_profiles)
    finally:
        db_in.close()

    core_transport_db = run_facit_db(
        in_uri,
        out_uri,
        time_val=50.0,
        code_parameters=DEFAULT_CODE_PARAMETERS_PATH,
        dd_version=dd_version,
    )
    da_db = _total(core_transport_db, "d")
    np.testing.assert_allclose(da_db, da, rtol=1e-12)


@pytest.mark.parametrize("dd_major", [3, 4])
def test_imas_muscle3_dd3_and_dd4(dd_major: int):
    """Mode 4: Real MUSCLE3 binary IMAS IDS coupling (DD 3.42.x & DD 4.x), strictly IDSs + XML."""
    pytest.importorskip("imas")
    pytest.importorskip("libmuscle")
    pytest.importorskip("ymmsl")
    dd_version = _resolve_test_dd(dd_major)
    if dd_version is None:
        pytest.skip(f"IMAS DD {dd_major}.x not active in this Python environment")

    from facit_imas import DEFAULT_CODE_PARAMETERS_PATH, run_facit_ids
    from facit_muscle3 import run_facit_ids_via_muscle3

    equilibrium, core_profiles = _make_sample_ids(dd_version)
    core_transport_direct = run_facit_ids(equilibrium, core_profiles, code_parameters=DEFAULT_CODE_PARAMETERS_PATH)
    core_transport_muscle3 = run_facit_ids_via_muscle3(
        equilibrium, core_profiles, code_parameters=DEFAULT_CODE_PARAMETERS_PATH
    )

    assert len(core_transport_muscle3.model) == 3
    d_dir, d_m3 = _total(core_transport_direct, "d"), _total(core_transport_muscle3, "d")
    v_dir, v_m3 = _total(core_transport_direct, "v"), _total(core_transport_muscle3, "v")
    np.testing.assert_allclose(d_m3, d_dir, rtol=1e-12)
    np.testing.assert_allclose(v_m3, v_dir, rtol=1e-12)
