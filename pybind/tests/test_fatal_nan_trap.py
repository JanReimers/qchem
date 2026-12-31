"""The preloaded NaN trap (libqcFPTrapPreload.so): fatal in a Python process of ours, from before numpy and qchem_py load."""
import os
import pathlib
import signal
import subprocess
import sys
import unittest

import qchem_py

HERE = pathlib.Path(qchem_py.__file__).parent
WATER = """
import qchem_py
c = qchem_py.Calculator([8, 1, 1], [0, 0, 0, 0, 1.43, 1.11, 0, -1.43, 1.11], basis="dzvp", model="HF", build_only=True)
"""


def python(code: str) -> subprocess.CompletedProcess:
    env = os.environ | {"LD_PRELOAD": str(HERE / "libqcFPTrapPreload.so"), "PYTHONPATH": str(HERE)}
    return subprocess.run([sys.executable, "-c", code], env=env, capture_output=True, text=True, timeout=100)


class FatalTrap(unittest.TestCase):
    def test_a_run_goes_through_when_nothing_is_wrong(self):
        r = python(WATER + "c.run_scf(lambda *row: None, 40)\nprint('converged', c.converged())")
        self.assertEqual(r.returncode, 0, r.stderr[-2000:])
        self.assertIn("converged True", r.stdout)

    def test_the_first_nan_ends_the_process_and_names_the_module(self):
        r = python("import qchem_py\nqchem_py.nan_trap_canary()\nprint('still here')")
        self.assertEqual(r.returncode, -signal.SIGABRT, r.stderr[-2000:])
        self.assertNotIn("still here", r.stdout)
        self.assertIn("[FP trap] SIGFPE, FE_INVALID: an operation made a NaN", r.stderr)
        self.assertRegex(r.stderr, r"\[FP trap\] site \S*qchem_py")
        self.assertIn("[FP trap] end", r.stderr)

    def test_it_names_the_run_in_progress(self):
        r = python(WATER + """
import ctypes
m = ctypes.CDLL("libm.so.6"); m.sqrt.restype = ctypes.c_double; m.sqrt.argtypes = [ctypes.c_double]
def row(*r):
    m.feenableexcept(1); m.sqrt(-1.0)        # the row callback is outside the trap: switched on again
c.run_scf(row, 40)
""")
        self.assertEqual(r.returncode, -signal.SIGABRT, r.stderr[-2000:])
        self.assertRegex(r.stderr, r"\[FP trap\] in run \S+")


if __name__ == "__main__":
    unittest.main()
