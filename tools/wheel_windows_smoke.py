"""Exercise the installed Windows images and identify the DLLs used by the loader."""
import ctypes
import os
import sys
from importlib.metadata import distribution
from pathlib import Path


def loaded_path(name: str) -> Path:
    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    module = kernel.GetModuleHandleW
    module.argtypes = [ctypes.c_wchar_p]
    module.restype = ctypes.c_void_p
    handle = module(name)
    if not handle:
        raise ctypes.WinError(ctypes.get_last_error())
    filename = kernel.GetModuleFileNameW
    filename.argtypes = [ctypes.c_void_p, ctypes.c_wchar_p, ctypes.c_uint32]
    buf = ctypes.create_unicode_buffer(32768)
    if not 0 < filename(handle, buf, len(buf)) < len(buf):
        raise ctypes.WinError(ctypes.get_last_error())
    return Path(buf.value).resolve()


def main(order: str) -> None:
    dist = distribution("epcsaft")
    root = Path(dist.locate_file("")).resolve()
    asl_path = root / "epcsaft/epcsaft_asl.dll"
    if order == "asl-first":
        # An ASL consumer has no package import to register delvewheel's directory.
        with os.add_dll_directory(str(root / "epcsaft.libs")):
            asl = ctypes.CDLL(str(asl_path))
    elif order == "cyipopt-first":
        import cyipopt
    elif order != "engine-first":
        raise ValueError(order)

    import epcsaft

    if order == "engine-first":
        import cyipopt
    if order != "asl-first":
        print(order, cyipopt.__version__)
        asl = ctypes.CDLL(str(asl_path))
    print(order, asl.funcadd_ASL, epcsaft._core.linear_solver())
    if epcsaft._core.linear_solver() != "mumps":
        raise ValueError("expected MUMPS")

    for path in dist.files or ():
        if path.suffix.lower() in (".dll", ".pyd"):
            loaded = loaded_path(path.name)
            print(loaded)
            if loaded != Path(dist.locate_file(path)).resolve():
                raise ValueError(f"{path.name} loaded from outside the wheel: {loaded}")


if __name__ == "__main__":
    main(sys.argv[1])
