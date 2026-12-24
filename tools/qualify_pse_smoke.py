"""Smoke-test a candidate Engine against the hash-pinned published PSE wrapper."""

import argparse
import hashlib
import json
import operator
import re
import shutil
import subprocess
import tempfile
from email.parser import BytesParser
from pathlib import Path
from urllib.parse import urlsplit
from urllib.request import urlopen
from zipfile import BadZipFile, ZipFile

OPS = {"<": operator.lt, "<=": operator.le, ">": operator.gt, ">=": operator.ge,
       "==": operator.eq, "!=": operator.ne}


def version(value):
    """Order canonical public releases, including a/b/rc, post and dev suffixes."""
    match = re.fullmatch(r"(\d+(?:\.\d+)*)(?:(a|b|rc)(\d+))?(?:\.post(\d+))?(?:\.dev(\d+))?", value)
    if not match:
        raise ValueError(f"unsupported version: {value!r}")
    release, pre, number, post, dev = match.groups()
    parts = list(map(int, release.split(".")))
    while len(parts) > 1 and not parts[-1]:
        parts.pop()
    # A bare dev release comes before alpha. Post-dev follows the base release.
    phase = -1 if dev and not pre and not post else ("a", "b", "rc", None).index(pre)
    return tuple(parts), phase, int(number or 0), int(post or -1), int(dev) if dev else float("inf")


def bounds(spec):
    for item in spec.split(","):
        match = re.fullmatch(r"(>=|<=|==|!=|~=|<|>)\s*(\S+)", item.strip())
        if not match:
            raise ValueError(f"unsupported requirement: {spec!r}")
        op, limit = match.groups()
        version(limit)
        if op == "~=":
            prefix = list(map(int, re.match(r"\d+(?:\.\d+)*", limit)[0].split(".")))[:-1]
            if not prefix:
                raise ValueError(f"invalid compatible release: {item}")
            prefix[-1] += 1
            yield ">=", limit
            yield "<", ".".join(map(str, prefix))
        else:
            yield op, limit


def metadata(path, name):
    with ZipFile(path) as wheel:
        paths = [n for n in wheel.namelist() if re.fullmatch(r"[^/]+\.dist-info/METADATA", n)]
        if len(paths) != 1:
            raise ValueError(f"expected one METADATA in {path}")
        msg = BytesParser().parsebytes(wheel.read(paths[0]), headersonly=True)
    if msg.defects or msg.get_all("Name") != [name] or len(msg.get_all("Version", [])) != 1:
        raise ValueError(f"invalid {name} METADATA")
    version(msg["Version"])
    return msg


def requirements(wrapper, candidate):
    engine = []
    others = {}
    for raw in wrapper.get_all("Requires-Dist", []):
        req, sep, marker = raw.partition(";")
        if sep and re.fullmatch(r"""\s*extra\s*==\s*(['"])[\w.-]+\1\s*""", marker):
            continue
        match = re.fullmatch(r"([\w.-]+)\s*(.*)", req.strip())
        if sep or not match:
            raise ValueError(f"unsupported core requirement: {raw}")
        name, spec = match.groups()
        limits = list(bounds(spec)) if spec else []
        if name.lower() == "epcsaft":
            engine.extend(limits)
        else:
            others[req.strip()] = (name, limits)
    if not engine:
        raise ValueError("missing epcsaft version requirement")
    caps = []
    for op, limit in engine:
        if not OPS[op](version(candidate), version(limit)):
            if op not in ("<", "<="):
                raise ValueError(f"epcsaft {candidate} violates {op}{limit}")
            caps.append((op, limit))
    return caps, others


def qualify(venv, engine, wrapper):
    candidate = metadata(engine, "epcsaft")["Version"]
    pse = metadata(wrapper, "epcsaft-pse")
    caps, others = requirements(pse, candidate)
    python = str(venv / "bin/python")
    subprocess.run(["uv", "venv", "--python", "3.13", str(venv)], check=True)
    install = ["uv", "pip", "install", "--no-sources"]
    target = ["--python", python]
    packages = [f"{engine}[idaes]", *others, "pytest"] if caps else [str(engine), "pytest", str(wrapper)]
    subprocess.run([*install, *target, *packages], check=True)
    subprocess.run(["uv", "pip", "check", *target], check=True)
    if not caps:
        return
    subprocess.run([*install, "--no-deps", *target, str(wrapper)], check=True)
    expected = {"epcsaft": candidate, "epcsaft-pse": pse["Version"]}
    names = [*expected, *(name for name, _ in others.values())]
    script = ("import json, sys; from importlib.metadata import version; "
              "print(json.dumps({n: version(n) for n in sys.argv[1:]}))")
    installed = json.loads(subprocess.check_output([python, "-c", script, *names]))
    for name, wanted in expected.items():
        if installed[name] != wanted:
            raise ValueError(f"expected {name} {wanted}, installed {installed[name]}")
    for req, (name, limits) in others.items():
        if any(not OPS[op](version(installed[name]), version(limit)) for op, limit in limits):
            raise ValueError(f"{name} {installed[name]} violates {req}")
    for op, limit in caps:
        print(f"epcsaft {'>=' if op == '<' else '>'} {limit} metadata compatibility is verified by epcsaft-pse D7")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--venv", type=Path, required=True)
    parser.add_argument("--engine-wheel", type=Path, required=True)
    parser.add_argument("--pse-sha256", required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--pse-url")
    source.add_argument("--pse-wheel", type=Path)
    args = parser.parse_args(argv)
    try:
        with tempfile.TemporaryDirectory() as folder:
            if args.pse_url:
                wrapper = Path(folder) / Path(urlsplit(args.pse_url).path).name
                with urlopen(args.pse_url, timeout=60) as response, wrapper.open("wb") as output:
                    shutil.copyfileobj(response, output)
            else:
                wrapper = Path(folder) / args.pse_wheel.name
                shutil.copyfile(args.pse_wheel, wrapper)
            with wrapper.open("rb") as stream:
                if hashlib.file_digest(stream, "sha256").hexdigest() != args.pse_sha256.lower():
                    raise ValueError("PSE wheel SHA-256 mismatch")
            qualify(args.venv, args.engine_wheel, wrapper)
    except (BadZipFile, OSError, ValueError, subprocess.CalledProcessError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
