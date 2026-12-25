"""Run from the repository root with: python -m unittest discover tests"""

import contextlib
import io
import os
import shutil
import sys
import tempfile
import unittest
from unittest import mock

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXAMPLE = os.path.join(ROOT, "example")
sys.path.insert(0, ROOT)

import iHBEQuant as ihb  # noqa: E402

CONFIG = """
[SYSTEM]
xyz_file = {xyz}
[THEORY]
method   = MP2
basis    = aug-cc-pVTZ
keywords = scf=tight
[THRESHOLDS]
covtol_cutoff   = 0.3
hb_distance_min = 1.3
hb_distance_max = 2.3
hb_angle_min    = 120
[RUN]
mode = {mode}
"""

WATER_DIMER = """6
water dimer
O  -1.551007  -0.114520   0.000000
H  -1.934259   0.762503   0.000000
H  -0.599677   0.040712   0.000000
O   1.350625   0.111469   0.000000
H   1.680398  -0.373741  -0.758561
H   1.680398  -0.373741   0.758561
"""


class WorkDirCase(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir)
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(self.dir)

    def write(self, name, text):
        with open(name, "w", encoding="utf-8") as f:
            f.write(text)
        return name

    def config(self, xyz="a.xyz", mode="gen", extra=""):
        return self.write("INPUT.cfg", CONFIG.format(xyz=xyz, mode=mode) + extra)

    def run_main(self):
        self.output = io.StringIO()
        with contextlib.redirect_stdout(self.output), \
                contextlib.redirect_stderr(self.output):
            return ihb.main([])

    def read(self, name):
        with open(name, encoding="utf-8") as f:
            return f.read()


class ConfigTest(WorkDirCase):
    def test_file_list_over_several_lines(self):
        cfg = ihb.load_config(self.config("[a.xyz   # first\n  b.xyz,\n\n]"))
        self.assertEqual(cfg.xyz_files, ["a.xyz", "b.xyz"])

    def test_old_threshold_names(self):
        path = self.write("old.cfg", "[SYSTEM]\nxyz_file = a.xyz\n"
                                     "[THRESHOLDS]\nhb_max_dist = 2.2\nhb_min_angle = 0\n")
        cfg = ihb.load_config(path)
        self.assertEqual((cfg.d_max, cfg.a_min), (2.2, 0.0))

    def test_unknown_mode(self):
        with self.assertRaises(ihb.InputError):
            ihb.load_config(self.config(mode="calculate"))


class LogTest(unittest.TestCase):
    SCF = " SCF Done:  E(RHF) =  -76.0600000000     A.U. after   10 cycles\n"
    MP2 = " E2 =    -0.2000000000D+00 EUMP2 =    -0.76260000000000D+02\n"
    CCSD = (" DE(Corr)= -0.20811613     E(CORR)=     -76.268116130     "
            "Delta=-1.55D-03\n")

    def test_energy_of_requested_method(self):
        triples = " CCSD(T)= -0.76275000000D+02\n"
        for text, energy in [(self.SCF, -76.06),
                             (self.SCF + self.MP2, -76.26),
                             (self.SCF + self.MP2 + self.CCSD, -76.26811613),
                             (self.SCF + self.MP2 + self.CCSD + triples, -76.275)]:
            self.assertAlmostEqual(ihb.parse_log(text).energy, energy, places=8)

    def test_double_hybrid(self):
        text = self.SCF + (" E2(B2PLYP) =    -0.1000000000D+00 "
                           "E(B2PLYP) =    -0.76400000000000D+02\n")
        self.assertAlmostEqual(ihb.parse_log(text).energy, -76.4)


class GeometryTest(WorkDirCase):
    def test_atom_count_must_match(self):
        with self.assertRaises(ihb.InputError):
            ihb.read_xyz(self.write("a.xyz", WATER_DIMER.replace("6", "7", 1)))

    def test_labels_follow_gaussian_input(self):
        # Same dimer with the atoms of the two molecules mixed.
        lines = WATER_DIMER.splitlines()
        mixed = lines[:2] + [lines[i] for i in (2, 5, 3, 6, 4, 7)]
        cfg = ihb.load_config(self.config())
        cluster = ihb.Cluster(ihb.read_xyz(self.write("a.xyz", "\n".join(mixed))), cfg)
        self.assertEqual(cluster.monomers, [[0, 1, 2], [3, 4, 5]])
        self.assertEqual([cluster.hbond_label(hb) for hb in cluster.hbonds],
                         ["O1-H3...O4"])


class WorkflowTest(WorkDirCase):
    def test_f1o2_reference(self):
        shutil.copy(os.path.join(EXAMPLE, "F1O2.xyz"), ".")
        shutil.copytree(os.path.join(EXAMPLE, "F1O2"), "F1O2")
        self.config("F1O2.xyz", mode="cal")
        self.assertEqual(self.run_main(), 0)
        self.assertNotIn("WARNING", self.output.getvalue())
        for text in (self.output.getvalue(), self.read("F1O2/F1O2_summary.txt")):
            self.assertEqual(text.count("Cite us:"), 1)
        for title in ("CALCULATION DETAILS", "COORDINATES"):
            self.assertNotIn(title, self.output.getvalue())
            self.assertIn(title, self.read("F1O2/F1O2_summary.txt"))

        rows = [line.split()[-3:] for line in self.read("F1O2/F1O2_summary.txt").splitlines()
                if line.startswith("HB") and line[2].isdigit()]
        self.assertEqual(rows, [["6.309", "3.418", "2.891"],
                                ["7.623", "4.732", "2.891"],
                                ["11.740", "8.850", "2.890"]])

    def test_other_examples(self):
        expected = {
            "F1N2": ["16.292", "5.048", "5.258"],
            "O2S2": ["5.585", "7.514", "4.177", "5.101"],
        }
        for name, mta in expected.items():
            with self.subTest(name):
                shutil.copy(os.path.join(EXAMPLE, name + ".xyz"), ".")
                shutil.copytree(os.path.join(EXAMPLE, name), name)
                shutil.copy(os.path.join(EXAMPLE, name + ".cfg"), "INPUT.cfg")
                self.assertEqual(self.run_main(), 0)
                self.assertNotIn("WARNING", self.output.getvalue())
                rows = [line.split()[-3] for line in self.output.getvalue().splitlines()
                        if line.startswith("HB") and line[2].isdigit()]
                self.assertEqual(rows, mta)

    def test_log_of_another_geometry(self):
        shutil.copytree(os.path.join(EXAMPLE, "F1O2"), "F1O2")
        with open(os.path.join(EXAMPLE, "F1O2.xyz"), encoding="utf-8") as f:
            xyz = f.read()
        self.config("F1O2.xyz", mode="cal")

        # Moving an atom of M1 affects the logs that contain M1.
        self.write("F1O2.xyz", xyz.replace("1.636242", "1.646242", 1))
        self.assertEqual(self.run_main(), 0)
        output = self.output.getvalue()
        for name in ("M", "mono_M1", "frag_M2", "frag_M3", "dimer_M1M2"):
            self.assertIn(f"F1O2_{name}.log has another geometry", output)
        for name in ("mono_M2", "frag_M1", "dimer_M2M3"):
            self.assertNotIn(f"F1O2_{name}.log has another geometry", output)
        self.assertIn("logs have another geometry than F1O2.xyz",
                      self.read("F1O2/F1O2_summary.txt"))

        # Rounding of the coordinates is not a change.
        self.write("F1O2.xyz", xyz.replace("1.636242", "1.6362", 1))
        self.run_main()
        self.assertNotIn("WARNING", self.output.getvalue())

    def test_dimer_has_no_overlap_fragment(self):
        self.write("a.xyz", WATER_DIMER)
        self.config()
        self.assertEqual(self.run_main(), 0)
        self.assertFalse(os.path.exists("a/a_frag_M1M2.gjf"))

        hb = ihb.HBond(0, 2, 3, 0, 1, 0, 0, 0, 0)
        energies = {"M": -152.01, "frag_M1": -76.0, "frag_M2": -76.0,
                    "mono_M1": -76.0, "mono_M2": -76.0,
                    "dimer_M1M2": -152.01, "frag_M1M2": 0.0}
        energy = ihb.hbond_energy(hb, energies)
        self.assertEqual(energy.mta, energy.dimer)
        self.assertEqual(energy.coop, 0.0)

    def test_run_mode_skips_finished_jobs(self):
        self.write("a.xyz", WATER_DIMER)
        self.config(mode="run")
        os.mkdir("a")
        self.write("a/a_M.log", LogTest.SCF + " Normal termination of Gaussian 16\n")
        started = []

        def fake_g16(command):
            started.append(command[1])
            self.write(command[1].replace(".gjf", ".log"),
                       LogTest.SCF + " Normal termination of Gaussian 16\n")
            return mock.Mock(returncode=0)

        with mock.patch.object(ihb.shutil, "which", return_value="g16"), \
                mock.patch.object(ihb.subprocess, "run", side_effect=fake_g16):
            self.assertEqual(self.run_main(), 0)
        self.assertEqual(sorted(started), ["a/a_dimer_M1M2.gjf", "a/a_frag_M1.gjf",
                                           "a/a_frag_M2.gjf", "a/a_mono_M1.gjf",
                                           "a/a_mono_M2.gjf"])

    def test_missing_file_is_reported(self):
        self.config("none.xyz")
        self.assertEqual(self.run_main(), 1)


if __name__ == "__main__":
    unittest.main()
