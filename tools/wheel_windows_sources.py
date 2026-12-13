"""Match Windows DLLs to the exact conda-forge source recipes and license files."""
import json
import os
import re
import shutil
import tarfile
from importlib import import_module
from pathlib import Path
from zipfile import ZipFile

import yaml
from wheel_native import engine_members

builder = import_module("build-source-set")
IPOPT = "epcsaft_ipopt_31420.dll"


def mumps_notices(source: Path, notices: Path) -> None:
    with tarfile.open(source) as tar:
        def read(path):
            member, = (m for m in tar if m.name.partition("/")[2] == path)
            return builder.member_bytes(tar, member.name)

        for name, path in (("PORD", "PORD/README"), ("MUMPS", "LICENSE"),
                           ("CeCILL-C_V1-en.txt", "doc/CeCILL-C_V1-en.txt"),
                           ("CeCILL-C_V1-fr.txt", "doc/CeCILL-C_V1-fr.txt")):
            (notices / name).write_bytes(read(path))
        # Same embedded AMD and LAPACK notices as tools/build-mumps.sh.
        for name, path, start in (("AMD", "ana_orderings", b"AMD, Copyright"),
                                  ("LAPACK", "dlr_core", b"Copyright (c) 1992-2017")):
            data = read(f"src/{path}.F")
            first = data.index(start)
            last = data.index(b"\n", data.index(b"POSSIBILITY OF SUCH DAMAGE", first))
            (notices / f"MUMPS-{name}").write_bytes(data[data.rfind(b"\n", 0, first)+1:last+1])


def package(cache: Path, dll: Path) -> Path:
    """Identify the staged bytes even when the cache has several builds."""
    owners = [p for p in cache.glob(f"*/Library/bin/{dll.name}") if builder.sha(p) == builder.sha(dll)]
    if len(owners) != 1:
        raise ValueError(f"expected one cached owner of {dll.name}, found {owners}")
    return owners[0].parents[2]


def conda_source(owner: Path, stage: Path, sources: Path) -> dict:
    info = owner / "info"
    metadata = json.loads((info / "index.json").read_bytes())
    name = metadata["name"]
    license_files = sorted(p for p in (info / "licenses").rglob("*") if p.is_file())
    (stage / "notices" / name).write_bytes(b"\n".join(p.read_bytes() for p in license_files))
    # Retain the build recipe, including the Windows patches and the BLAS
    # forwarder generator, together with the recipe's hashed upstream source.
    tree = stage / owner.name
    shutil.copytree(info / "recipe", tree / "recipe")
    rendered = tree / "recipe/rendered_recipe.yaml"
    if rendered.exists():
        recipe = yaml.safe_load(rendered.read_bytes())
        inputs = recipe.get("finalized_sources") or recipe["finalized_cache_sources"]
    else:
        inputs = yaml.safe_load((tree / "recipe/meta.yaml").read_bytes())["source"]
    for item in inputs if isinstance(inputs, list) else [inputs]:
        url = item["url"]
        archive = tree / Path(url).name
        builder.download(url, archive)
        if builder.sha(archive) != item["sha256"]:
            raise ValueError(f"wrong source digest for {url}")
        if name == "mumps-seq":
            mumps_notices(archive, stage / "notices")
    target = sources / f"win-64-{owner.name}.tar.gz"
    builder.pack(tree, target, int(os.environ["SOURCE_DATE_EPOCH"]))
    return {"origin": f"conda-forge/win-64/{owner.name}", "license": f"third-party/{name}",
            "source": target.name, "source_sha256": builder.sha(target)}


def provenance(wheel: Path, abi: str, stage: Path, cache: Path, sources: Path) -> dict:
    pins = builder.pins(builder.ROOT)
    ipopt, = (s for s in pins if s.startswith("Ipopt-"))
    url, digest = pins[ipopt]
    builder.download(url, sources / ipopt)
    if builder.sha(sources / ipopt) != digest:
        raise ValueError("wrong Ipopt source digest")
    for name, notice in (("eigen", "Eigen"), ("libboost-headers", "Boost")):
        licenses, = cache.glob(f"{name}-[0-9]*/info/licenses")
        (stage / "notices" / notice).write_bytes(
            b"\n".join(p.read_bytes() for p in sorted(licenses.rglob("*")) if p.is_file())
        )
    with ZipFile(wheel) as archive:
        members = archive.namelist()
    engine = engine_members(members, "win_amd64", abi)
    dependencies = {}
    for path in sorted(set(members) - set(engine.values())):
        if not path.lower().endswith(".dll"):
            continue
        if not path.startswith("epcsaft.libs/"):
            raise ValueError(f"unexpected DLL location: {path}")
        original = re.sub(r"-[0-9a-f]{32}(?=\.dll$)", "", Path(path).name.lower())
        if original == IPOPT:
            dependencies[path] = {"origin": url, "license": "third-party/Ipopt", "source": ipopt, "source_sha256": digest}
        else:
            dependencies[path] = conda_source(package(cache, stage / original), stage, sources)
    return dependencies
