"""One timing gate on the Linux host, shared with the wheel publisher."""

import os
import subprocess
import sys
from pathlib import Path

if sys.platform == "linux":
    import fcntl

PATH = Path("/tmp/epcsaft-timing-gate.lock")


def acquire():
    """Return a descriptor. A subprocess can inherit the same open file description."""
    path = PATH.resolve()
    for fd in Path("/proc/self/fd").iterdir():
        if fd.is_symlink() and fd.resolve() == path:
            lock = os.dup(int(fd.name))
            break
    else:
        lock = os.open(path, os.O_CREAT | os.O_RDONLY, 0o666)
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        print(f"waiting for {path}", flush=True)
        fcntl.flock(lock, fcntl.LOCK_EX)
    return lock


def run_timed(args, lock):
    """Keep the caller's lock available to a timing subprocess."""
    return subprocess.run(args, pass_fds=() if lock is None else (lock,), check=False)
