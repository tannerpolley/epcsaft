"""Isolate the two PhaseJet form instantiations with the production compiler flags."""

import json
import os
import shlex
import subprocess
import sys
from pathlib import Path

directory = Path(sys.argv[1]).resolve()
commands = json.loads(
    Path("build/engine-meson/shared/compile_commands.json").read_text()
)
record = next(row for row in commands if row["file"].endswith("/phase_hessian_jet.cpp"))
working = Path(record["directory"])
source = (working / record["file"]).read_text()
command = shlex.split(record["command"])
command = command[1:] if command[0].endswith("ccache") else command

for variant in ("fixed", "dynamic"):
    available = next(
        int(line.split()[1])
        for line in Path("/proc/meminfo").read_text().splitlines()
        if line.startswith("MemAvailable:")
    )
    assert available >= 12 * 1024 * 1024, available
    (directory / f"jet-{variant}-compile-memory.txt").write_text(
        subprocess.check_output(["free", "-g"], text=True)
    )
    body = source
    lines = (
        "    if (dynamic) return phase_jet<PhaseJet<0, Second>, Second>(args...);",
    )
    if variant == "dynamic":
        begin = body.index("    switch (width)")
        end = body.index("\n}", begin)
        body = body[:begin] + body[end:]
        body = body.replace(
            lines[0], "    return phase_jet<PhaseJet<0, Second>, Second>(args...);"
        )
    else:
        body = body.replace(lines[0] + "\n", "")
    form_source = directory / f"jet-{variant}-instantiation.cpp"
    obj = directory / f"jet-{variant}-instantiation.o"
    form_source.write_text(body)
    args = list(command)
    args[args.index("-o") + 1] = str(obj)
    args[args.index("-MF") + 1] = str(obj.with_suffix(".d"))
    args[args.index("-MQ") + 1] = str(obj)
    args[args.index("-c") + 1] = str(form_source)
    log = directory / f"jet-{variant}-compile.log"
    with log.open("w") as file:
        print(shlex.join(args), flush=True, file=file)
        subprocess.run(
            ["/usr/bin/time", "-v", *args],
            cwd=working,
            check=True,
            stdout=file,
            stderr=file,
            env={**os.environ, "EPCSAFT_BUILD_JOBS": "6"},
        )
    with (directory / f"jet-{variant}-object-size.txt").open("w") as file:
        subprocess.run(["size", obj], check=True, stdout=file)
