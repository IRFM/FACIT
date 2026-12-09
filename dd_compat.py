"""Data Dictionary compatibility layer (DD 3.x and DD 4.x) for FACIT.

Python counterpart of ``fortran_src/dd_compat.h``, following the ITER IMAS
compatibility conventions used in PION (``dd_compat.py``) and TORBEAM
(``tests/test_imas/dd_compat.py``).

Key design properties:
- **Zero IMAS import at module load**: pure-Python FACIT users without IMAS
  installed can import FACIT without errors.
- **Dual DD 3.42.x / DD 4.x support**: resolves the active DD version from an
  explicit ``dd_version`` argument, the ``IMAS_VERSION`` environment variable,
  or the installed ``imas`` default.
- **Dual IMAS Python bindings**: supports both open-source ``imas-python``
  (``imas.IDSFactory``) and EasyBuild ``IMAS-AL-Python``.
"""

from __future__ import annotations

import os
from typing import Any


def parse_dd_version(dd_version: str | None = None) -> tuple[str | None, int, int]:
    """Return ``(version_str, major, minor)`` for the target Data Dictionary."""
    import re

    ver = dd_version or os.getenv("IMAS_VERSION")
    if not ver:
        try:
            import imas

            if hasattr(imas, "IDSFactory"):
                ver = str(imas.IDSFactory().version)
            elif hasattr(imas, "dd_zip"):
                ver = str(imas.dd_zip.latest_dd_version())
            else:
                # EasyBuild IMAS-AL-Python: check DD version in path or IDS class
                m = re.search(r"DD-(\d+\.\d+(?:\.\d+)?)", str(getattr(imas, "__file__", "")))
                if m:
                    ver = m.group(1)
                elif hasattr(imas, "core_transport"):
                    core_transport_probe = imas.core_transport()
                    if hasattr(core_transport_probe, "read_data_dictionary_version"):
                        ver = str(core_transport_probe.read_data_dictionary_version())
        except Exception:
            ver = None
    if not ver:
        return None, 4, 0
    parts = str(ver).split(".")
    try:
        major = int(parts[0])
    except (ValueError, IndexError):
        major = 4
    try:
        minor = int(parts[1]) if len(parts) > 1 else 0
    except ValueError:
        minor = 0
    return str(ver), major, minor


# Module-level defaults matching pion/dd_compat.py & torbeam/tests/test_imas/dd_compat.py
DD_VERSION, DD_MAJOR, DD_MINOR = parse_dd_version()
DD3: bool = DD_MAJOR < 4

# Component names (matching fortran_src/dd_compat.h)
B_FIELD_PHI: str = "b_field_phi" if (DD_MAJOR >= 4 or (DD_MAJOR == 3 and DD_MINOR >= 42)) else "b_field_tor"
ION_NAME: str = "name" if (DD_MAJOR >= 4 or (DD_MAJOR == 3 and DD_MINOR >= 42)) else "label"
PSI_MAGNETIC_AXIS: str = "psi_magnetic_axis" if DD_MAJOR >= 4 else "psi_axis"
COCOS_PSI: float = 1.0 if DD_MAJOR >= 4 else -1.0


def is_dd4(dd_version: str | None = None) -> bool:
    """Return True iff ``dd_version`` (or active DD) is DD 4.x."""
    _, major, _ = parse_dd_version(dd_version)
    return major >= 4


def z_n_value(z: float, dd_version: str | None = None) -> int | float:
    """Return ``element.z_n`` typed for the target DD (INT_0D in DD4, FLT_0D in DD3)."""
    return int(round(float(z))) if is_dd4(dd_version) else float(z)


def get_ion_name(ion: Any) -> str:
    """Read ``ion.name`` (DD >= 3.42) with fallback to ``ion.label`` (DD < 3.42)."""
    for attr in ("name", "label"):
        val = getattr(ion, attr, None)
        if val is not None and str(val).strip():
            return str(val).strip()
    return ""


def set_ion_name(ion: Any, value: str, dd_version: str | None = None) -> None:
    """Set ``ion.name`` (DD >= 3.42) or ``ion.label`` (DD < 3.42) cleanly."""
    _, major, minor = parse_dd_version(dd_version)
    preferred = ("name", "label") if (major >= 4 or (major == 3 and minor >= 42)) else ("label", "name")
    for attr in preferred:
        if hasattr(ion, attr):
            setattr(ion, attr, str(value))
            return


def get_b_field_phi_axis(time_slice: Any) -> float | None:
    """Read ``magnetic_axis.b_field_phi`` (DD >= 3.42) with ``b_field_tor`` fallback."""
    ma = getattr(getattr(time_slice, "global_quantities", None), "magnetic_axis", None)
    if ma is None:
        return None
    for attr in ("b_field_phi", "b_field_tor"):
        raw = getattr(ma, attr, None)
        if raw is None:
            continue
        try:
            val = float(raw)
        except (TypeError, ValueError):
            continue
        if abs(val) < 1e20 and val == val and abs(val) > 1e-6:
            return val
    return None


def get_psi_axis(time_slice: Any) -> float | None:
    """Read ``psi_magnetic_axis`` (DD4) or ``psi_axis`` (DD3)."""
    gq = getattr(time_slice, "global_quantities", None)
    if gq is None:
        return None
    for attr in ("psi_magnetic_axis", "psi_axis"):
        raw = getattr(gq, attr, None)
        if raw is None:
            continue
        try:
            val = float(raw)
        except (TypeError, ValueError):
            continue
        if abs(val) < 1e20 and val == val:
            return val
    return None


def make_ids(ids_name: str, dd_version: str | None = None) -> Any:
    """Instantiate an empty IMAS IDS across both ``imas-python`` and ``IMAS-AL-Python``."""
    import imas

    ver, _, _ = parse_dd_version(dd_version)
    if hasattr(imas, "IDSFactory"):
        if ver:
            try:
                return imas.IDSFactory(ver).new(ids_name)
            except Exception:
                pass
        return imas.IDSFactory().new(ids_name)
    # Legacy IMAS-AL-Python fallback
    cls = getattr(imas, ids_name)
    return cls()


def to_running_dd(ids: Any, dd_version: str | None = None) -> Any:
    """Convert ``ids`` to ``dd_version`` (or active DD) if it differs."""
    import imas

    ver, _, _ = parse_dd_version(dd_version)
    if not ver or not hasattr(imas, "convert_ids"):
        return ids
    cur = str(getattr(getattr(ids.ids_properties, "version_put", None), "data_dictionary", "") or "")
    if cur and cur != ver:
        return imas.convert_ids(ids, ver)
    return ids


def get_slice(entry: Any, ids_name: str, time: float, dd_version: str | None = None) -> Any:
    """Read the time slice closest to ``time`` from an IMAS DBEntry in the target DD."""
    try:
        from imas.ids_defs import CLOSEST_INTERP
    except ImportError:
        try:
            from imas.imasdef import CLOSEST_INTERP
        except ImportError:
            CLOSEST_INTERP = 1

    try:
        try:
            ids = entry.get_slice(ids_name, float(time), CLOSEST_INTERP, autoconvert=False)
        except TypeError:
            ids = entry.get_slice(ids_name, float(time), CLOSEST_INTERP)
    except Exception:
        return None
    return to_running_dd(ids, dd_version=dd_version)


def time_array(entry: Any, ids_name: str) -> Any:
    """Read the time array of an IDS from an IMAS DBEntry."""
    import numpy as np

    try:
        ids = entry.get(ids_name, lazy=True, autoconvert=False)
    except TypeError:
        ids = entry.get(ids_name)
    t = getattr(ids, "time", [])
    return np.asarray(getattr(t, "value", t), dtype=float).copy()
