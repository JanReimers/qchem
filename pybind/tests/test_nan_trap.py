"""An invalid floating-point operation in a run ends the run, not the Python session (qchem::FPTrapRecording, doc/Records/FPTrap.md).

The NaN inside an SCF is planted from the row callback: the binding suspends the trap around it (a caller's NaNs are its own), so the
callback arms it again itself (feenableexcept, through ctypes) and divides 0 by 0 on the run's own thread.

    ctest -R Pybind          (a -DQCHEM_PYBIND=ON tree with qchem_py built)
    PYTHONPATH=build/Release/pybind python3 pybind/tests/test_nan_trap.py
"""
import ctypes
import ctypes.util
import json
import os
import pathlib
import subprocess
import sys
import tempfile
import unittest

import qchem_py

LIBM = ctypes.CDLL(ctypes.util.find_library("m"))
LIBM.sqrt.restype, LIBM.sqrt.argtypes = ctypes.c_double, [ctypes.c_double]
FE_INVALID = 1                                                                   # x86
SYMBOLIZE = pathlib.Path(__file__).resolve().parents[2] / "scripts/fptrap-symbolize"


def helium():
    return qchem_py.Calculator.atom(2, 0, json.dumps({"schema": 2, "model": "HF"}), build_only=True)


class NaNTrap(unittest.TestCase):
    def test_a_nan_raises_and_its_line_is_named(self):
        with self.assertRaises(qchem_py.InvalidOperation) as got:
            qchem_py.nan_trap_canary()
        self.assertIsInstance(got.exception, RuntimeError)
        self.assertIn("made a NaN", got.exception.what)
        with tempfile.NamedTemporaryFile("w", suffix=".log") as f:
            f.write(got.exception.log)
            f.flush()
            traps = json.loads(subprocess.run([sys.executable, SYMBOLIZE, "--json", f.name], capture_output=True, text=True, check=True).stdout)
        self.assertRegex(traps[0]["stack"][0]["where"], r"pybind/qchem_bridge\.cpp:\d+", traps)

    def test_a_nan_argument_is_refused_by_name(self):
        nan = float("nan")
        for args, name in ((dict(positions=[0, 0, nan, 0, 0, 1.4]), r"positions\[2\]"), (dict(smearing_kT=nan), "smearing_kT"),
                           (dict(net_charges=[0.0, nan]), r"net_charges\[1\]")):
            with self.assertRaisesRegex(ValueError, name + " is NaN"):
                qchem_py.Calculator(**{**dict(numbers=[1, 1], positions=[0, 0, 0, 0, 0, 1.4]), **args})
        with self.assertRaisesRegex(ValueError, "tol is NaN"):
            qchem_py.point_group([1, 1], [0, 0, 0, 0, 0, 1.4], nan)

    def test_a_cell_without_a_number_is_none_never_a_nan(self):
        rows = []
        helium().run_scf(lambda iteration, energy, cells: rows.append(cells), 50)
        values = [c[1] for cells in rows for c in cells]
        self.assertTrue(any(v is None for v in values), "helium's rows have cells with no number (a \"----\")")
        self.assertFalse(any(v is not None and v != v for v in values), "a NaN reached Python")

    def test_a_nan_in_an_scf_ends_the_run_saves_no_state_and_the_session_goes_on(self):
        calc, seen = helium(), []

        def step(iteration, energy, cells):
            seen.append(iteration)
            if len(seen) == 2:
                LIBM.feenableexcept(FE_INVALID)
                LIBM.sqrt(-1.0)
        with tempfile.TemporaryDirectory() as d:
            state = os.path.join(d, "he.h5")
            with self.assertRaises(qchem_py.InvalidOperation) as got:
                calc.run_scf(step, 50, save_to=state)
            self.assertFalse(os.path.exists(state), "a poisoned run's state was saved")
            self.assertEqual(len(seen), 2, "the run went on, or showed a row made of untrustworthy numbers")
            self.assertTrue(got.exception.run.startswith("Z=2 "), got.exception.run)      # the atom's report run
            self.assertIn("[FP trap] end", got.exception.log)
            again, rows = helium(), []                                           # the same session, a clean run
            self.assertTrue(again.run_scf(lambda *row: rows.append(row), 50, save_to=state), again.failure())
            self.assertGreater(len(rows), 2)
            self.assertTrue(os.path.exists(state))

    def test_the_callers_own_nan_is_not_the_runs(self):
        self.assertTrue(helium().run_scf(lambda *row: LIBM.sqrt(-1.0), 50))


if __name__ == "__main__":
    unittest.main()
