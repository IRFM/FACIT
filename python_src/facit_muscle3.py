"""Self-sufficient MUSCLE3 actor and workflow driver for FACIT (DD 3.42.x & DD 4.x).

Strictly obeys the IMAS / MUSCLE3 actor contract:
- Exchanges **ONLY serialized IMAS IDSs** over MUSCLE3 ports:
  ``F_INIT: [equilibrium_in, core_profiles_in]`` -> ``O_F: [core_transport_out]``.
- Configuration is passed **ONLY via the XML ``code_parameters`` file**
  (MUSCLE3 setting ``code_parameters``, mirroring ``pion.code_parameters`` in
  ``~/public/git/pion/coupling.ymmsl``).
- Zero out-of-band pickle files or non-IDS data channels.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

_THIS_DIR = Path(__file__).resolve().parent
_FACIT_ROOT = _THIS_DIR.parent
for _p in (str(_FACIT_ROOT), str(_THIS_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import dd_compat  # noqa: E402
from facit_imas import DEFAULT_CODE_PARAMETERS_PATH, run_facit_ids  # noqa: E402


class FacitMuscle3Actor:
    """Persistent MUSCLE3 actor wrapping FACIT strictly over binary IMAS IDSs + XML code_parameters."""

    def __init__(self, *, code_parameters: str | Path | None = None) -> None:
        self.code_parameters = str(code_parameters) if code_parameters else str(DEFAULT_CODE_PARAMETERS_PATH)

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
            xml_param = self.code_parameters
            try:
                setting_cp = instance.get_setting("code_parameters", "str")
                if setting_cp:
                    xml_param = str(setting_cp)
            except KeyError:
                pass

            equilibrium_msg = instance.receive("equilibrium_in")
            core_profiles_msg = instance.receive("core_profiles_in")

            equilibrium = dd_compat.make_ids("equilibrium")
            equilibrium.deserialize(equilibrium_msg.data)
            core_profiles = dd_compat.make_ids("core_profiles")
            core_profiles.deserialize(core_profiles_msg.data)

            core_transport = run_facit_ids(equilibrium, core_profiles, code_parameters=xml_param)
            instance.send(
                "core_transport_out",
                Message(equilibrium_msg.timestamp, data=core_transport.serialize()),
            )


def run_workflow_component(
    in_uri: str,
    out_uri: str,
    *,
    time_val: float | None = None,
) -> None:
    """MUSCLE3 workflow driver component for FACIT's standalone ``coupling.ymmsl``."""
    import imas
    from libmuscle import Instance, Message
    from ymmsl import Operator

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
                t_req = float(time_val)
            else:
                t_arr = dd_compat.time_array(db_in, "core_profiles")
                t_req = float(t_arr[0]) if len(t_arr) > 0 else 0.0
            equilibrium = dd_compat.get_slice(db_in, "equilibrium", t_req)
            core_profiles = dd_compat.get_slice(db_in, "core_profiles", t_req)
        finally:
            db_in.close()

        t_stamp = float(core_profiles.time[0]) if len(core_profiles.time) > 0 else t_req
        instance.send("equilibrium_out", Message(t_stamp, data=equilibrium.serialize()))
        instance.send("core_profiles_out", Message(t_stamp, data=core_profiles.serialize()))

        core_transport_msg = instance.receive("core_transport_in")
        core_transport = dd_compat.make_ids("core_transport")
        core_transport.deserialize(core_transport_msg.data)

        db_out = imas.DBEntry(out_uri, "w")
        try:
            db_out.put(core_transport)
        finally:
            db_out.close()


def run_facit_ids_via_muscle3(
    equilibrium: Any,
    core_profiles: Any,
    code_parameters: str | Path | None = None,
) -> Any:
    """Run FACIT through a real 2-component MUSCLE3 simulation in a clean subprocess.

    Exchanges **ONLY** binary-serialized IMAS IDSs (``equilibrium`` + ``core_profiles`` ->
    ``core_transport``) over real ``libmuscle`` conduits + XML ``code_parameters`` via
    MUSCLE3 ``Settings``. Returns **ONLY** the ``core_transport`` IDS.
    """
    xml_path = str(code_parameters) if code_parameters is not None else str(DEFAULT_CODE_PARAMETERS_PATH)
    t_val = float(core_profiles.time[0]) if len(getattr(core_profiles, "time", [])) > 0 else 0.0

    meta = getattr(core_profiles, "metadata", None)
    dd_ver = str(meta.version) if (meta is not None and getattr(meta, "version", None)) else None

    with tempfile.TemporaryDirectory(prefix="facit_m3_") as tmp:
        tmp_p = Path(tmp)
        equilibrium_bin = tmp_p / "equilibrium.bin"
        core_profiles_bin = tmp_p / "core_profiles.bin"
        core_transport_bin = tmp_p / "core_transport.bin"
        equilibrium_bin.write_bytes(equilibrium.serialize())
        core_profiles_bin.write_bytes(core_profiles.serialize())

        runner_py = tmp_p / "run_facit_m3.py"
        runner_py.write_text(
            f"""
import sys
from pathlib import Path
sys.path.insert(0, {str(_FACIT_ROOT)!r})
sys.path.insert(0, {str(_THIS_DIR)!r})

from libmuscle import Instance, KEEPS_NO_STATE_FOR_NEXT_USE, Message
from libmuscle.runner import run_simulation
from ymmsl import Component, Conduit, Configuration, Model, Operator, Ports, Settings

import dd_compat
from facit_imas import run_facit_ids

dd_ver = {dd_ver!r}
t_val = {t_val!r}
xml_param = {xml_path!r}
equilibrium_bytes = Path({str(equilibrium_bin)!r}).read_bytes()
core_profiles_bytes = Path({str(core_profiles_bin)!r}).read_bytes()
core_transport_bin = Path({str(core_transport_bin)!r})

def _driver():
    inst = Instance({{
        Operator.O_I: ["equilibrium_out", "core_profiles_out"],
        Operator.S: ["core_transport_in"],
    }})
    while inst.reuse_instance():
        inst.send("equilibrium_out", Message(t_val, data=equilibrium_bytes))
        inst.send("core_profiles_out", Message(t_val, data=core_profiles_bytes))
        core_transport_msg = inst.receive("core_transport_in")
        core_transport_bin.write_bytes(bytes(core_transport_msg.data))

def _facit():
    inst = Instance(
        {{
            Operator.F_INIT: ["equilibrium_in", "core_profiles_in"],
            Operator.O_F: ["core_transport_out"],
        }},
        KEEPS_NO_STATE_FOR_NEXT_USE,
    )
    while inst.reuse_instance():
        code_parameters_xml = inst.get_setting("code_parameters", "str")
        equilibrium_msg = inst.receive("equilibrium_in")
        core_profiles_msg = inst.receive("core_profiles_in")
        equilibrium = dd_compat.make_ids("equilibrium", dd_version=dd_ver)
        equilibrium.deserialize(equilibrium_msg.data)
        core_profiles = dd_compat.make_ids("core_profiles", dd_version=dd_ver)
        core_profiles.deserialize(core_profiles_msg.data)
        core_transport = run_facit_ids(equilibrium, core_profiles, code_parameters=code_parameters_xml)
        inst.send("core_transport_out", Message(equilibrium_msg.timestamp, data=core_transport.serialize()))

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
run_simulation(Configuration(model, Settings({{"facit.code_parameters": xml_param}})), {{"driver": _driver, "facit": _facit}})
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
        if proc.returncode != 0 or not core_transport_bin.is_file():
            tail = (proc.stderr or proc.stdout or "").strip()[-500:]
            raise RuntimeError(f"FACIT MUSCLE3 execution failed (rc={proc.returncode}): {tail}")

        core_transport = dd_compat.make_ids("core_transport", dd_version=dd_ver)
        core_transport.deserialize(core_transport_bin.read_bytes())
        return core_transport


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="FACIT standalone MUSCLE3 actor / workflow driver.")
    parser.add_argument("--role", choices=("actor", "workflow"), default="actor", help="MUSCLE3 component role")
    parser.add_argument(
        "--code-parameters",
        default=str(DEFAULT_CODE_PARAMETERS_PATH),
        help="Path to XML code_parameters file (actor role)",
    )
    parser.add_argument("--in-uri", default=os.getenv("FACIT_INPUT_URI", ""), help="Input IMAS URI (workflow role)")
    parser.add_argument("--out-uri", default=os.getenv("FACIT_OUTPUT_URI", ""), help="Output IMAS URI (workflow role)")
    parser.add_argument("--time", type=float, default=None, help="Optional time slice [s] (workflow role)")
    parser.add_argument("--m3flag", type=int, default=int(os.getenv("M3FLAG", "1")), help="1 = run MUSCLE3 loop")
    args = parser.parse_args(argv)

    if args.m3flag != 1:
        print("Set M3FLAG=1 (or --m3flag 1) to run FACIT under MUSCLE3, or use python_src/facit_imas.py without MUSCLE3.")
        return

    if args.role == "actor":
        FacitMuscle3Actor(code_parameters=args.code_parameters).run()
    else:
        if not args.in_uri or not args.out_uri:
            raise SystemExit("Workflow role requires --in-uri / --out-uri (or FACIT_INPUT_URI / FACIT_OUTPUT_URI).")
        t_env = os.getenv("FACIT_TIME")
        t_req = args.time if args.time is not None else (float(t_env) if t_env else None)
        run_workflow_component(args.in_uri, args.out_uri, time_val=t_req)


if __name__ == "__main__":
    main()
