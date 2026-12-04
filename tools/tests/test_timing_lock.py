"""A launcher can hold the timing lock across the publisher and its worker."""

import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

TOOLS = Path(__file__).resolve().parents[1]


@unittest.skipUnless(sys.platform == "linux", "the host timing gate is Linux-only")
class TimingLockTest(unittest.TestCase):
    def test_nested_publisher_and_worker_share_one_lock(self):
        with tempfile.TemporaryDirectory() as directory:
            lock = Path(directory) / "timing.lock"
            env = {**os.environ, "PYTHONPATH": str(TOOLS), "TEST_LOCK": str(lock)}
            code = """
import os
from pathlib import Path
import subprocess
import sys

import timing_lock

timing_lock.PATH = Path(os.environ["TEST_LOCK"])
fd = timing_lock.acquire()
if sys.argv[1] == "worker":
    print("worker acquired timing lock")
else:
    # An independent contender cannot pass while the inherited descriptor is locked.
    denied = subprocess.run(["flock", "-n", timing_lock.PATH, "true"])
    assert denied.returncode == 1
    result = timing_lock.run_timed([sys.executable, "-c", sys.argv[2], "worker"], fd)
    sys.exit(result.returncode)
"""
            result = subprocess.run(
                ["flock", lock, sys.executable, "-c", code, "publisher", code],
                capture_output=True, text=True, env=env, timeout=5, check=True,
            )
            self.assertEqual(result.stdout.strip(), "worker acquired timing lock")


if __name__ == "__main__":
    unittest.main()
