"""Portable executable properties for DileptonEmission (standard library only).

Run with --executable PATH. All inputs/outputs are temporary;
the source checkout and its saved event outputs are never modified.
"""

from __future__ import annotations

import argparse
import math
import os
from pathlib import Path
import struct
import subprocess
import tempfile
import unittest


def music_bytes(cells, *, dx=0.5, dtau=0.25, deta=1.0):
    # Native-endian float32 MUSIC mode 12, without optional fields.
    header = [1.0, dtau, 3, dx, dx, 0, 0, 0, 5, deta, 2*deta,
              0, 0, 0, 0, 11]
    values = header + [value for cell in cells for value in cell]
    return struct.pack(f"={len(values)}f", *values)


def cell(*, ieta=2, ix=1, itau=0, temperature=0.3, ux=0., uy=0., uz=0.):
    return [itau, ix, 1, ieta, 3.0, 1.0, temperature, 1/3, ux, uy, uz]


class ExecutableTests(unittest.TestCase):
    source: Path
    executable: Path

    def run_event(self, payload=None, *, threads=1, overrides=None,
                  success=True, error_text=None):
        with tempfile.TemporaryDirectory(prefix="dilepton-validation-") as tmp:
            root = Path(tmp)
            (root / "results").mkdir()
            (root / "results/evolution_all_xyeta.dat").write_bytes(
                music_bytes([cell()]) if payload is None else payload)
            # Use stable test settings, then the supported command-line overrides.
            (root / "parameters.dat").write_bytes(
                (Path(__file__).parent / "fixtures/parameters.dat").read_bytes())
            params = dict(dilepton_emission_rate=0, differential_flag=0,
                          test_code_flag=0, nm=3, np=4, nphi=24, nrapidity=1,
                          norder=3, photon_q_i=0.4, photon_q_f=1.4,
                          photon_phi_q_i=0, photon_phi_q_f=2*math.pi,
                          photon_y_i=0, photon_y_f=0,
                          dilepton_mass_i=0.4, dilepton_mass_f=1.2,
                          use_logarithmic_mass_grid=0, ETAmax=1,
                          include_shearvisc_deltaf=0,
                          include_baryondiff_deltaf=0, turn_on_muB=0,
                          turn_off_transverse_flow=0)
            params.update(overrides or {})
            if params["differential_flag"] == 1:
                params.setdefault("nTcut", 5)
                params.setdefault("n_tau_cut", 7)
            env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE")
            proc = subprocess.run(
                [str(self.executable), *(f"{k}={v}" for k, v in params.items())],
                cwd=root, env=env, capture_output=True, text=True, timeout=30)
            log = proc.stdout + proc.stderr
            self.last_log = log
            if not success:
                self.assertNotEqual(proc.returncode, 0, log)
                if error_text:
                    self.assertIn(error_text.lower(), log.lower())
                return {}
            self.assertEqual(proc.returncode, 0, log)
            files = sorted(p for p in (root / "results").glob("*.dat")
                           if p.name != "evolution_all_xyeta.dat")
            self.assertTrue(files, log)
            tables = {}
            for path in files:
                rows = [[float(x) for x in line.split()]
                        for line in path.read_text().splitlines() if line.strip()]
                self.assertTrue(rows, path.name)
                self.assertTrue(all(math.isfinite(x) for row in rows for x in row),
                                f"Nonfinite output in {path.name}")
                tables[path.name] = rows
            self.assertIn("Total_dilepton_eq_Spvn.dat", tables)
            self.assertEqual(len(tables["Total_dilepton_eq_Spvn.dat"]), params['nm']*params['np'])
            return tables

    def assert_same(self, a, b):
        self.assertEqual(a.keys(), b.keys())
        for name in a:
            self.assertEqual(len(a[name]), len(b[name]), name)
            for ra, rb in zip(a[name], b[name]):
                self.assertEqual(len(ra), len(rb), name)
                for x, y in zip(ra, rb):
                    self.assertTrue(math.isclose(x, y, rel_tol=3e-6, abs_tol=1e-12),
                                    f"{name}: {x} != {y}")

    def test_static_box_absolute_analytic_rate(self):
        tables = self.run_event()
        # Independent analytic rate at rest; volume is tau*dtau*dx^2*deta.
        # Output is dN/(2pi pT dpT M dM dy), equal to V4*dR/d4q here.
        temperature = struct.unpack("=f", struct.pack("=f", 0.3))[0]
        volume = 1.0 * 0.25 * 0.5**2 * 1.0
        prefactor = (2/3) * (1/137)**2 / (2*math.pi**4) / 0.19733**4
        for mass, pt, observed, *_ in tables["Total_dilepton_eq_Spvn.dat"]:
            omega = math.hypot(mass, pt)
            x, y = omega/temperature, pt/temperature
            expected = volume * prefactor / y / math.expm1(x) * math.log(
                math.cosh((x+y)/4) / math.cosh((x-y)/4))
            self.assertTrue(math.isclose(observed, expected, rel_tol=1e-5),
                            f"M={mass}, pT={pt}: {observed} != {expected}")

    def test_volume_and_cell_additivity(self):
        base = self.run_event()
        variants = [music_bytes([cell()], dtau=0.5),
                    music_bytes([cell()], dx=1.0),
                    music_bytes([cell(), cell(ix=2)])]
        for payload, scale in zip(variants, [2, 4, 2]):
            with self.subTest(scale=scale):
                observed = self.run_event(payload)
                for a, b in zip(base["Total_dilepton_eq_Spvn.dat"],
                                observed["Total_dilepton_eq_Spvn.dat"]):
                    self.assertTrue(math.isclose(b[2], scale*a[2], rel_tol=3e-6))

    def test_rapidity_cut_rejects_both_signs(self):
        base = self.run_event()
        for ieta in (0, 4):  # eta_s=-2 and +2, both outside ETAmax=1
            with self.subTest(ieta=ieta):
                self.assert_same(base, self.run_event(music_bytes([cell(), cell(ieta=ieta)])))

    def test_zero_yield_has_zero_harmonics(self):
        tables = self.run_event(music_bytes([cell(temperature=0.08)]))
        for name, rows in tables.items():
            if name.endswith("_Spvn.dat"):
                for row in rows:
                    self.assertEqual(row[2], 0, name)
                    for start in range(3, len(row), 4):
                        self.assertEqual(row[start+1:start+4], [0, 0, 0], name)

    def test_more_threads_than_cells(self):
        payload = music_bytes([cell(), cell(ix=2), cell(itau=1)])
        self.assert_same(self.run_event(payload), self.run_event(payload, threads=8))

        moving = music_bytes([cell(ieta=1, ux=.8), cell(ux=-.4)])
        at_rest = music_bytes([cell(), cell()])
        overrides = {"test_code_flag": 1}
        self.assert_same(self.run_event(at_rest, overrides=overrides),
                         self.run_event(moving, threads=8, overrides=overrides))

    def test_isotropy_and_equilibrium_channels(self):
        tables = self.run_event()
        eq = tables["Total_dilepton_eq_Spvn.dat"]
        for row in eq:
            self.assertGreater(row[2], 0)
            for start in range(3, len(row), 4):
                for value in row[start+1:start+4]:
                    self.assertLess(abs(value), 1e-7)
        for channel in ("visc", "diff", "tot"):
            # These files contain equilibrium PLUS the indicated correction.
            self.assert_same({"rows": eq},
                             {"rows": tables[f"Total_dilepton_{channel}_Spvn.dat"]})

    def test_malformed_music_fails_promptly(self):
        valid = music_bytes([cell()])
        cases = [(valid[:20], "complete evolution file header"),
                 (valid[:-4], "truncated cell record"),
                 (valid[:64], "no cell records")]
        for payload, message in cases:
            with self.subTest(message=message):
                self.run_event(payload, success=False, error_text=message)

    def test_degenerate_differential_grid_fails(self):
        self.run_event(success=False, error_text="nTcut >= 2",
                       overrides=dict(differential_flag=1, nTcut=1, n_tau_cut=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help=argparse.SUPPRESS)
    parser.add_argument("--executable", required=True, type=Path)
    args, rest = parser.parse_known_args()
    ExecutableTests.executable = args.executable.resolve()
    if not ExecutableTests.executable.is_file():
        parser.error("--executable must name a compiled executable")
    unittest.main(argv=[__file__, *rest], verbosity=2)
