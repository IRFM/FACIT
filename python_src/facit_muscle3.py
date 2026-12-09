"""Self-sufficient MUSCLE3 actor and workflow driver for FACIT (DD 3.42.x & DD 4.x).

Follows the ITER MUSCLE3 actor pattern used in PION (``run_pion.py`` + ``coupling.ymmsl``):

- **Actor role** (``python3 python_src/facit_muscle3.py --role actor`` or ``M3FLAG=1``):
  Receives serialized IMAS ``equilibrium`` + ``core_profiles`` IDSs on ``F_INIT`` ports
  (``equilibrium_in``, ``core_profiles_in``), runs FACIT via :func:`facit_imas.run_facit_ids`
  using ``dd_compat.py`` (supporting both DD 3.x and DD 4.x), and sends serialized
  ``core_transport`` on ``O_F`` port ``core_transport_out``.
- **Workflow role** (``python3 python_src/facit_muscle3.py --role workflow``):
  Used by FACIT's standalone ``coupling.ymmsl`` / ``./run_muscle`` script to read
  ``$FACIT_INPUT_URI``, exchange IDSs over MUSCLE3 conduits with the ``facit`` actor,
  and write ``core_transport`` to ``$FACIT_OUTPUT_URI``.
- **Programmatic helper** (:func:`run_facit_ids_via_muscle3`):
  Runs an isolated 2-component MUSCLE3 simulation in a clean subprocess so external
  callers (such as METIS) can couple to FACIT via MUSCLE3 without ``os.chdir`` or
  ``fork()``-after-threads hazards.
"""

from __future__ import annotations

import argparse
import os
import pickle
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

import numpy as np

_THIS_DIR = Path(__file__).resolve().parent
_FACIT_ROOT = _THIS_DIR.parent
for _p in (str(_FACIT_ROOT), str(_THIS_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import dd_compat  # noqa: E402
from facit_imas import run_facit_ids  # noqa: E402


class FacitMuscle3Actor:
    """Persistent MUSCLE3 actor wrapping FACIT over binary IMAS IDSs (DD3 & DD4)."""

    def __init__(self, *, dd_version: str | None = None, Aa: float = 184.0) -> None:
        self.dd_version = dd_version
        self.Aa = float(Aa)

    def run(self) -> None:
        from libmuscle import KEEPS_NO_STATE_FOR_NEXT_USE, Instance, Message
        from ymmsl import Operator

        instance = Instance(
            {
                Operator.F_INIT: ["equilibrium_in", "core_profiles_in"],
                Operator.O_F: ["core_transport_out"],
            },
            KEEPS_NO_STATE_FOR_NEXT_USE,
        )

        while instance.reuse_instance():
            dd_ver = self.dd_version
            try:
                s_dd = instance.get_setting("dd_version", "str")
                if s_dd:
                    dd_ver = str(s_dd)
            except KeyError:
                pass
            aa_val = self.Aa
            try:
                aa_val = float(instance.get_setting("Aa", "float"))
            except KeyError:
                pass
            t_idx = 0
            try:
                t_idx = int(instance.get_setting("time_idx", "int"))
            except KeyError:
                pass

            eq_msg = instance.receive("equilibrium_in")
            cp_msg = instance.receive("core_profiles_in")

            eq = dd_compat.make_ids("equilibrium", dd_version=dd_ver)
            eq.deserialize(eq_msg.data)
            cp = dd_compat.make_ids("core_profiles", dd_version=dd_ver)
            cp.deserialize(cp_msg.data)

            ct, _ = run_facit_ids(eq, cp, time_idx=t_idx, dd_version=dd_ver, Aa=aa_val)
            instance.send("core_transport_out", Message(eq_msg.timestamp, data=ct.serialize()))


def run_workflow_component(
    in_uri: str,
    out_uri: str,
    *,
    time_val: float | None = None,
    dd_version: str | None = None,
) -> None:
    """MUSCLE3 workflow driver component for FACIT's standalone ``coupling.ymmsl``."""
    import imas
    from libmuscle import Instance, Message
    from ymmsl import Operator

    ver_str, _, _ = dd_compat.parse_dd_version(dd_version)
    instance = Instance(
        {
            Operator.O_I: ["equilibrium_out", "core_profiles_out"],
            Operator.S: ["core_transport_in"],
        }
    )
    while instance.reuse_instance():
        db_in = imas.DBEntry(in_uri, "r")
        try:
            if time_val is not None:
                eq = dd_compat.get_slice(db_in, "equilibrium", float(time_val), dd_version=ver_str)
                cp = dd_compat.get_slice(db_in, "core_profiles", float(time_val), dd_version=ver_str)
            else:
                eq = dd_compat.to_running_dd(db_in.get("equilibrium"), dd_version=ver_str)
                cp = dd_compat.to_running_dd(db_in.get("core_profiles"), dd_version=ver_str)
        finally:
            db_in.close()

        t_stamp = float(eq.time[0]) if len(eq.time) > 0 else 0.0
        instance.send("equilibrium_out", Message(t_stamp, data=eq.serialize()))
        instance.send("core_profiles_out", Message(t_stamp, data=cp.serialize()))

        ct_msg = instance.receive("core_transport_in")
        ct = dd_compat.make_ids("core_transport", dd_version=ver_str)
        ct.deserialize(ct_msg.data)

        db_out = imas.DBEntry(out_uri, "w")
        try:
            db_out.put(ct)
        finally:
            db_out.close()


def run_facit_ids_via_muscle3(
    equilibrium: Any,
    core_profiles: Any,
    *,
    time_idx: int = 0,
    dd_version: str | None = None,
    Aa: float = 184.0,
) -> tuple[Any, dict[str, Any]]:
    """Run FACIT through a real 2-component MUSCLE3 simulation in a clean subprocess.

    Exchanges binary-serialized IMAS IDSs (``equilibrium`` + ``core_profiles`` ->
    ``core_transport``) over real ``libmuscle`` conduits. Works with both DD 3.x and DD 4.x.
    """
    ver_str, _, _ = dd_compat.parse_dd_version(dd_version)
    t_arr = np.asarray(getattr(core_profiles, "time", [0.0]), dtype=float).ravel()
    ti = max(0, min(int(time_idx), max(0, t_arr.size - 1)))
    t_val = float(t_arr[ti]) if t_arr.size > ti else 0.0

    with tempfile.TemporaryDirectory(prefix="facit_m3_") as tmp:
        tmp_p = Path(tmp)
        eq_bin = tmp_p / "equilibrium.bin"
        cp_bin = tmp_p / "core_profiles.bin"
        ct_bin = tmp_p / "core_transport.bin"
        res_pkl = tmp_p / "facit_result.pkl"
        eq_bin.write_bytes(equilibrium.serialize())
        cp_bin.write_bytes(core_profiles.serialize())

        runner_py = tmp_p / "run_facit_m3.py"
        runner_py.write_text(
            f"""
import pickle, sys
from pathlib import Path
sys.path.insert(0, {str(_FACIT_ROOT)!r})
sys.path.insert(0, {str(_THIS_DIR)!r})

from libmuscle import Instance, KEEPS_NO_STATE_FOR_NEXT_USE, Message
from libmuscle.runner import run_simulation
from ymmsl import Component, Conduit, Configuration, Model, Operator, Ports, Settings

import dd_compat
from facit_imas import run_facit_ids

dd_ver = {ver_str!r}
ti = {ti!r}
t_val = {t_val!r}
Aa = {float(Aa)!r}
eq_bytes = Path({str(eq_bin)!r}).read_bytes()
cp_bytes = Path({str(cp_bin)!r}).read_bytes()
ct_bin = Path({str(ct_bin)!r})
res_pkl = Path({str(res_pkl)!r})

def _driver():
    inst = Instance({{
        Operator.O_I: ["equilibrium_out", "core_profiles_out"],
        Operator.S: ["core_transport_in"],
    }})
    while inst.reuse_instance():
        inst.send("equilibrium_out", Message(t_val, data=eq_bytes))
        inst.send("core_profiles_out", Message(t_val, data=cp_bytes))
        ct_msg = inst.receive("core_transport_in")
        ct_bin.write_bytes(bytes(ct_msg.data))

def _facit():
    inst = Instance(
        {{
            Operator.F_INIT: ["equilibrium_in", "core_profiles_in"],
            Operator.O_F: ["core_transport_out"],
        }},
        KEEPS_NO_STATE_FOR_NEXT_USE,
    )
    while inst.reuse_instance():
        eq_msg = inst.receive("equilibrium_in")
        cp_msg = inst.receive("core_profiles_in")
        eq = dd_compat.make_ids("equilibrium", dd_version=dd_ver)
        eq.deserialize(eq_msg.data)
        cp = dd_compat.make_ids("core_profiles", dd_version=dd_ver)
        cp.deserialize(cp_msg.data)
        ct, res_d = run_facit_ids(eq, cp, time_idx=ti, dd_version=dd_ver, Aa=Aa)
        res_d["backend"] = f"MUSCLE3 + IMAS IDS (DD {{dd_ver or 'default'}})"
        res_pkl.write_bytes(pickle.dumps(res_d))
        inst.send("core_transport_out", Message(eq_msg.timestamp, data=ct.serialize()))

model = Model(
    "facit_muscle3_coupling",
    [
        Component("driver", "driver", None, Ports(o_i=["equilibrium_out", "core_profiles_out"], s=["core_transport_in"])),
        Component("facit", "facit", None, Ports(f_init=["equilibrium_in", "core_profiles_in"], o_f=["core_transport_out"])),
    ],
    [
        Conduit("driver.equilibrium_out", "facit.equilibrium_in"),
        Conduit("driver.core_profiles_out", "facit.core_profiles_in"),
        Conduit("facit.core_transport_out", "driver.core_transport_in"),
    ],
)
run_simulation(Configuration(model, Settings()), {{"driver": _driver, "facit": _facit}})
""",
            encoding="utf-8",
        )
        proc = subprocess.run(
            [sys.executable, str(runner_py)],
            cwd=str(tmp_p),
            capture_output=True,
            text=True,
            timeout=120,
        )
        if proc.returncode != 0 or not ct_bin.is_file() or not res_pkl.is_file():
            tail = (proc.stderr or proc.stdout or "").strip()[-500:]
            raise RuntimeError(f"FACIT MUSCLE3 execution failed (rc={proc.returncode}): {tail}")

        ct_out = dd_compat.make_ids("core_transport", dd_version=ver_str)
        ct_out.deserialize(ct_bin.read_bytes())
        res_out = pickle.loads(res_pkl.read_bytes())
        return ct_out, res_out


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="FACIT standalone MUSCLE3 actor / workflow driver.")
    parser.add_argument("--role", choices=("actor", "workflow"), default="actor", help="MUSCLE3 component role")
    parser.add_argument("--dd-version", default=None, help="Target IMAS DD version (default: $IMAS_VERSION)")
    parser.add_argument("--Aa", type=float, default=184.0, help="Impurity atomic mass number (default: 184 for W)")
    parser.add_argument("--in-uri", default=os.getenv("FACIT_INPUT_URI", ""), help="Input IMAS URI (workflow role)")
    parser.add_argument("--out-uri", default=os.getenv("FACIT_OUTPUT_URI", ""), help="Output IMAS URI (workflow role)")
    parser.add_argument("--time", type=float, default=None, help="Optional time slice [s] (workflow role)")
    parser.add_argument("--m3flag", type=int, default=int(os.getenv("M3FLAG", "1")), help="1 = run MUSCLE3 loop")
    args = parser.parse_args(argv)

    if args.m3flag != 1:
        print("Set M3FLAG=1 (or --m3flag 1) to run FACIT under MUSCLE3, or use python_src/facit_imas.py without MUSCLE3.")
        return

    if args.role == "actor":
        FacitMuscle3Actor(dd_version=args.dd_version, Aa=args.Aa).run()
    else:
        if not args.in_uri or not args.out_uri:
            raise SystemExit("Workflow role requires --in-uri / --out-uri (or FACIT_INPUT_URI / FACIT_OUTPUT_URI).")
        t_env = os.getenv("FACIT_TIME")
        t_req = args.time if args.time is not None else (float(t_env) if t_env else None)
        run_workflow_component(args.in_uri, args.out_uri, time_val=t_req, dd_version=args.dd_version)


if __name__ == "__main__":
    main()
