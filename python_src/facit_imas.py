"""Self-sufficient IMAS IDS interface for FACIT (supports BOTH DD 3.42.x and DD 4.x).

Strictly follows the IMAS actor contract:
- **Inputs:** ``equilibrium`` IDS, ``core_profiles`` IDS, and an XML ``code_parameters``
  file/string (default: ``input/input_facit.xml``).
- **Output:** ``core_transport`` IDS **only** (storing total neoclassical transport in
  ``model[0]``, Pfirsch-Schluter in ``model[1]``, Banana-Plateau in ``model[2]``, and
  Classical in ``model[3]``, plus ``code.parameters`` provenance).

Uses FACIT's own ``dd_compat.py`` (Python counterpart of ``fortran_src/dd_compat.h``)
and ``facit_runner.py`` — requires NO METIS dependency and NO MUSCLE3 dependency.
"""

from __future__ import annotations

import argparse
import sys
import xml.etree.ElementTree as ET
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

DEFAULT_CODE_PARAMETERS_PATH = _FACIT_ROOT / "input" / "input_facit.xml"

_E_CHARGE = 1.602176634e-19
_M_PROTON = 1.67262192369e-27


def load_code_parameters(code_parameters: str | Path | None = None) -> tuple[dict[str, Any], str]:
    """Parse FACIT XML ``code_parameters`` (file path or raw XML string).

    Returns ``(params_dict, xml_text)``.
    """
    defaults: dict[str, Any] = {
        "kernel": "multi_ion",
        "Aa": 184.0,
        "nth": 33,
        "pol_asym": True,
        "pol_asym_in": False,
        "full_geom": False,
        "solution": 2,
        "use_rotation": None,
    }
    xml_text = ""
    if code_parameters is None:
        if DEFAULT_CODE_PARAMETERS_PATH.is_file():
            xml_text = DEFAULT_CODE_PARAMETERS_PATH.read_text(encoding="utf-8")
    elif isinstance(code_parameters, Path):
        xml_text = code_parameters.read_text(encoding="utf-8")
    else:
        s = str(code_parameters).strip()
        if s.startswith("<"):
            xml_text = s
        elif s and Path(s).is_file():
            xml_text = Path(s).read_text(encoding="utf-8")
        elif s:
            raise FileNotFoundError(f"FACIT code_parameters XML file not found: {s}")

    if xml_text:
        root = ET.fromstring(xml_text)

        def _tag(name: str) -> str | None:
            el = root.find(name)
            return el.text.strip() if (el is not None and el.text is not None) else None

        if _tag("kernel") is not None:
            defaults["kernel"] = str(_tag("kernel")).strip().lower()
        if _tag("Aa") is not None:
            defaults["Aa"] = float(_tag("Aa"))  # type: ignore[arg-type]
        if _tag("nth") is not None:
            defaults["nth"] = int(float(_tag("nth")))  # type: ignore[arg-type]
        if _tag("pol_asym") is not None:
            defaults["pol_asym"] = bool(int(float(_tag("pol_asym"))))  # type: ignore[arg-type]
        if _tag("pol_asym_in") is not None:
            defaults["pol_asym_in"] = bool(int(float(_tag("pol_asym_in"))))  # type: ignore[arg-type]
        if _tag("full_geom") is not None:
            defaults["full_geom"] = bool(int(float(_tag("full_geom"))))  # type: ignore[arg-type]
        if _tag("solution") is not None:
            defaults["solution"] = int(float(_tag("solution")))  # type: ignore[arg-type]
        if _tag("use_rotation") is not None:
            rot_i = int(float(_tag("use_rotation")))  # type: ignore[arg-type]
            defaults["use_rotation"] = None if rot_i < 0 else bool(rot_i)

    return defaults, xml_text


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


def _detect_ids_dd(ids: Any) -> str | None:
    """Detect the Data Dictionary version carried by an input IDS (if available)."""
    meta = getattr(ids, "metadata", None)
    if meta is not None and getattr(meta, "version", None):
        return str(meta.version)
    vp = getattr(getattr(ids, "ids_properties", None), "version_put", None)
    if vp is not None and getattr(vp, "data_dictionary", None):
        s = str(vp.data_dictionary).strip()
        if s:
            return s
    return None


def run_facit_ids(
    equilibrium: Any,
    core_profiles: Any,
    code_parameters: str | Path | None = None,
) -> Any:
    """Run FACIT strictly on IMAS IDSs + XML ``code_parameters`` (DD 3.42.x or DD 4.x).

    Parameters
    ----------
    equilibrium : IMAS ``equilibrium`` IDS
        Single-slice (or multi-slice, matched by time) equilibrium IDS.
    core_profiles : IMAS ``core_profiles`` IDS
        Single-slice (or multi-slice; slice 0 is evaluated) core_profiles IDS.
    code_parameters : str | Path | None
        Path to XML code parameters file (default ``input/input_facit.xml``)
        or raw XML string.

    Returns
    -------
    core_transport : IMAS ``core_transport`` IDS
        Populated with 4 neoclassical models:
        - ``model[0]``: Total FACIT transport (``Da``, ``Vconv``, ``Flux_imp``)
        - ``model[1]``: Pfirsch-Schluter component (``FACIT_PS``: ``Da_PS``, ``Va_PS``)
        - ``model[2]``: Banana-Plateau component (``FACIT_BP``: ``Da_BP``, ``Va_BP``)
        - ``model[3]``: Classical component (``FACIT_CL``: ``Da_CL``, ``Va_CL``)
    """
    params, xml_text = load_code_parameters(code_parameters)
    Aa = float(params["Aa"])
    nth = int(params["nth"])

    dd_in = _detect_ids_dd(core_profiles) or _detect_ids_dd(equilibrium)
    ver_str, _, _ = dd_compat.parse_dd_version(dd_in)

    if len(core_profiles.profiles_1d) == 0:
        raise ValueError("core_profiles.profiles_1d is empty.")
    profiles_1d = core_profiles.profiles_1d[0]
    time_slice_val = _safe_scalar(
        profiles_1d, "time", float(core_profiles.time[0]) if len(core_profiles.time) > 0 else 0.0
    )

    n_equilibrium = len(equilibrium.time_slice)
    if n_equilibrium == 0:
        raise ValueError("equilibrium.time_slice is empty.")
    equilibrium_times = np.asarray(
        getattr(equilibrium, "time", np.arange(n_equilibrium, dtype=float)), dtype=float
    ).ravel()
    ti_equilibrium = (
        int(np.argmin(np.abs(equilibrium_times - time_slice_val))) if equilibrium_times.size == n_equilibrium else 0
    )
    equilibrium_slice = equilibrium.time_slice[ti_equilibrium]

    # Radial grid & core profiles
    xli = _safe_1d(profiles_1d.grid, "rho_tor_norm", np.linspace(0.0, 1.0, 21))
    nx = xli.size
    Te = np.maximum(10.0, _safe_1d(profiles_1d.electrons, "temperature", np.full(nx, 3e3)))
    Ne = np.maximum(1e17, _safe_1d(profiles_1d.electrons, "density", np.full(nx, 5e19)))

    # Ion temperature & main-ion species
    Ti_avg = _safe_1d(profiles_1d, "t_i_average", Te)
    ion_dens: list[np.ndarray] = []
    ion_z: list[np.ndarray] = []
    ion_a: list[float] = []
    for ion in getattr(profiles_1d, "ion", []):
        ni_arr = _safe_1d(ion, "density", np.array([]))
        if ni_arr.size != nx:
            ni_arr = _safe_1d(ion, "density_thermal", np.array([]))
        if ni_arr.size != nx or float(np.nanmax(ni_arr)) <= 0.0:
            continue
        a_val = _safe_scalar(ion.element[0], "a", 2.0) if len(getattr(ion, "element", [])) > 0 else 2.0
        z_val = _safe_scalar(
            ion,
            "z_ion",
            _safe_scalar(ion.element[0], "z_n", 1.0) if len(getattr(ion, "element", [])) > 0 else 1.0,
        )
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
    R0 = max(
        0.3,
        _safe_scalar(
            equilibrium_slice,
            "boundary.geometric_axis.r",
            _safe_scalar(equilibrium_slice, "global_quantities.magnetic_axis.r", 6.2),
        ),
    )
    a0 = max(0.05, _safe_scalar(equilibrium_slice, "boundary.minor_radius", 0.3 * R0))
    b_axis = dd_compat.get_b_field_phi_axis(equilibrium_slice)
    if b_axis is None:
        b_axis = _safe_scalar(equilibrium, "vacuum_toroidal_field.b0", 5.3)
        if abs(b_axis) < 1e-3:
            b_arr = np.asarray(getattr(equilibrium.vacuum_toroidal_field, "b0", [5.3]), dtype=float).ravel()
            b_axis = float(b_arr[min(ti_equilibrium, b_arr.size - 1)]) if b_arr.size else 5.3
    B0 = max(0.1, abs(float(b_axis)))

    equilibrium_1d = equilibrium_slice.profiles_1d
    equilibrium_x = _safe_1d(
        equilibrium_1d, "rho_tor_norm", np.linspace(0.0, 1.0, max(nx, len(getattr(equilibrium_1d, "psi", [])) or nx))
    )
    equilibrium_q = np.abs(_safe_1d(equilibrium_1d, "q", np.full(equilibrium_x.size, 2.0)))
    equilibrium_psi = _safe_1d(equilibrium_1d, "psi", np.linspace(0.0, 1.0, equilibrium_x.size))
    equilibrium_f = np.abs(_safe_1d(equilibrium_1d, "f", np.full(equilibrium_x.size, R0 * B0)))

    qmag = np.maximum(0.8, np.interp(xli, equilibrium_x, equilibrium_q))
    psi = np.interp(xli, equilibrium_x, equilibrium_psi)
    FV = np.interp(xli, equilibrium_x, equilibrium_f)

    Machi = np.zeros(nx)
    if len(getattr(profiles_1d, "ion", [])) > 0 and hasattr(profiles_1d.ion[0], "velocity"):
        vtor = _safe_1d(profiles_1d.ion[0].velocity, "toroidal", np.zeros(nx))
        if vtor.size == nx:
            vth = np.sqrt(2.0 * _E_CHARGE * Ti / (ion_a[0] * _M_PROTON))
            Machi = np.clip(np.abs(vtor) / np.maximum(vth, 1e3), 0.0, 0.8)

    kernel_name = str(params["kernel"])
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
        pol_asym=bool(params["pol_asym"]),
        pol_asym_in=bool(params["pol_asym_in"]),
        full_geom=bool(params["full_geom"]),
        use_rotation=params["use_rotation"],
        kernel=kernel_name,
        solution=int(params["solution"]),
        t_val=time_slice_val,
    )

    # Populate IMAS core_transport IDS ONLY (DD 3.42.x or DD 4.x via dd_compat)
    core_transport = dd_compat.make_ids("core_transport", dd_version=ver_str)
    core_transport.ids_properties.homogeneous_time = 1
    core_transport.ids_properties.comment = (
        f"FACIT ({kernel_name}) collisional impurity transport (DD {ver_str or 'default'})"
    )
    core_transport.code.name = "FACIT_MI" if kernel_name == "multi_ion" else "FACIT"
    core_transport.code.repository = "https://github.com/IRFM/FACIT"
    if xml_text:
        core_transport.code.parameters = xml_text
    core_transport.time = np.array([time_slice_val], dtype=float)

    imp_label = "W" if Aa > 150.0 else f"Imp(A={int(round(Aa))})"
    z_max = 74.0 if Aa > 150.0 else min(54.0, 0.45 * Aa)
    z_n_typed = dd_compat.z_n_value(z_max, dd_version=ver_str)

    # Store total + PS/BP/CL neoclassical decompositions inside standard core_transport.model[*]
    model_specs = [
        ("neoclassical", "FACIT total collisional impurity transport", res["Da"], res["Vconv"], res["Flux_imp"]),
        ("neoclassical", "FACIT_PS (Pfirsch-Schluter)", res["Da_PS"], res["Va_PS"], None),
        ("neoclassical", "FACIT_BP (Banana-Plateau)", res["Da_BP"], res["Va_BP"], None),
        ("neoclassical", "FACIT_CL (Classical)", res["Da_CL"], res["Va_CL"], None),
    ]
    core_transport.model.resize(len(model_specs))
    for m_idx, (m_name, m_desc, d_arr, v_arr, flux_arr) in enumerate(model_specs):
        model = core_transport.model[m_idx]
        model.identifier.name = m_name
        model.identifier.index = 1
        model.identifier.description = m_desc
        model.flux_multiplier = 0.0
        model.profiles_1d.resize(1)
        transport_1d = model.profiles_1d[0]
        transport_1d.time = time_slice_val

        transport_1d.grid_d.rho_tor_norm = xli.copy()
        transport_1d.grid_d.psi = psi.copy()
        if hasattr(transport_1d, "grid_v"):
            transport_1d.grid_v.rho_tor_norm = xli.copy()
            transport_1d.grid_v.psi = psi.copy()
        transport_1d.grid_flux.rho_tor_norm = xli.copy()
        transport_1d.grid_flux.psi = psi.copy()

        transport_1d.ion.resize(1)
        imp = transport_1d.ion[0]
        dd_compat.set_ion_name(imp, imp_label, dd_version=ver_str)
        imp.element.resize(1)
        imp.element[0].a = float(Aa)
        imp.element[0].z_n = z_n_typed
        if hasattr(imp, "z_ion_1d"):
            imp.z_ion_1d = res["Za"].copy()
        elif hasattr(imp, "z_ion"):
            imp.z_ion = float(np.mean(res["Za"]))
        imp.particles.d = d_arr.copy()
        imp.particles.v = v_arr.copy()
        if flux_arr is not None:
            imp.particles.flux = flux_arr.copy()

    return core_transport


def run_facit_db(
    in_uri: str,
    out_uri: str,
    *,
    time_val: float | None = None,
    code_parameters: str | Path | None = None,
    dd_version: str | None = None,
) -> Any:
    """Read ``equilibrium`` + ``core_profiles`` from ``in_uri``, write ``core_transport`` to ``out_uri``."""
    import imas

    ver_str, _, _ = dd_compat.parse_dd_version(dd_version)
    db_in = imas.DBEntry(in_uri, "r")
    try:
        if time_val is not None:
            t_req = float(time_val)
        else:
            t_arr = dd_compat.time_array(db_in, "core_profiles")
            t_req = float(t_arr[0]) if len(t_arr) > 0 else 0.0
        equilibrium = dd_compat.get_slice(db_in, "equilibrium", t_req, dd_version=ver_str)
        core_profiles = dd_compat.get_slice(db_in, "core_profiles", t_req, dd_version=ver_str)
    finally:
        db_in.close()

    if equilibrium is None or core_profiles is None:
        raise RuntimeError(f"Could not read equilibrium/core_profiles from {in_uri}")

    core_transport = run_facit_ids(equilibrium, core_profiles, code_parameters=code_parameters)
    db_out = imas.DBEntry(out_uri, "w")
    try:
        db_out.put(core_transport)
    finally:
        db_out.close()
    return core_transport


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="FACIT standalone IMAS driver (DD 3.42.x & DD 4.x).")
    parser.add_argument("--in-uri", required=True, help="Input IMAS URI (e.g. imas:hdf5?path=./in)")
    parser.add_argument("--out-uri", required=True, help="Output IMAS URI (e.g. imas:hdf5?path=./out)")
    parser.add_argument("--time", type=float, default=None, help="Optional time slice [s]")
    parser.add_argument(
        "--code-parameters",
        default=str(DEFAULT_CODE_PARAMETERS_PATH),
        help="Path to FACIT XML code_parameters file (default: input/input_facit.xml)",
    )
    parser.add_argument("--dd-version", default=None, help="Target IMAS DD version (default: $IMAS_VERSION)")
    args = parser.parse_args(argv)
    core_transport = run_facit_db(
        args.in_uri,
        args.out_uri,
        time_val=args.time,
        code_parameters=args.code_parameters,
        dd_version=args.dd_version,
    )
    imp = core_transport.model[0].profiles_1d[0].ion[0]
    da = np.asarray(imp.particles.d, dtype=float)
    va = np.asarray(imp.particles.v, dtype=float)
    print(
        f"FACIT IMAS OK at t={float(core_transport.time[0]):.2f}s | "
        f"Da=[{da.min():.3e}, {da.max():.3e}] m^2/s | "
        f"V=[{va.min():.3e}, {va.max():.3e}] m/s"
    )


if __name__ == "__main__":
    main()
