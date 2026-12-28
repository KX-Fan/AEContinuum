"""Unit and regression tests for local (not global eigenmode) frequencies."""
from pathlib import Path
import tempfile
import unittest

import numpy as np
from numpy.testing import assert_allclose
from scipy.constants import mu_0, proton_mass
from scipy.io import netcdf_file

from aecontinuum import Geometry, LowBranches, from_bout, from_gfile, local_gaps, solve
from aecontinuum.__main__ import DEMO, PROFILE
from aecontinuum.plot import coordinate, plot

N0 = 2.7e19
R0 = 2.0
B0 = 2.3
T = 2 * np.pi * np.arange(128) / 128


def cylinder(q=(1.43, 1.57)):
    q = np.array(q)
    f = np.full_like(q, R0 * B0)
    b = np.full((len(q), len(T)), B0)
    s = np.linspace(0.1, 0.9, len(q))
    return Geometry(
        s, np.sqrt(s), q, q.copy(), f, f * q, b, np.ones_like(b), pressure=np.full_like(q, 1.7e4)
    )


class TestPhysics(unittest.TestCase):
    def test_cylindrical_limit_and_scaling(self):
        g = cylinder()
        r = solve(g, 1, density=N0, m_range=(-1, 4))
        va = B0 / np.sqrt(mu_0 * 2 * proton_mass * N0)
        f = abs(1 - r.m / g.q[:, None]) * va / (2e3 * np.pi * R0)
        assert_allclose(r.freq_khz, np.sort(f, axis=1), rtol=1e-12)
        assert_allclose(r.diagonal_khz, f)
        self.assertEqual(local_gaps(r)[0]["width_kHz"], 0.0)
        assert_allclose(solve(g, -1, density=4 * N0, m_range=(-1, 4)).freq_khz, r.freq_khz / 2)

    def test_isolated_crossings_and_plateau(self):
        q = [1.7, 1.5, 1.43, 1.5 - 2e-15, 1.62]
        g = cylinder(q)
        gaps = local_gaps(solve(g, 1, density=N0))
        assert_allclose([row["psi_n"] for row in gaps], [0.3, 0.7], atol=1e-12)
        self.assertEqual(local_gaps(solve(cylinder([1.5, 1.5]), 1, density=N0)), [])

    def test_two_harmonic_gap(self):
        # H is constant and J = J0 (1 + 2 epsilon cos(theta)).
        # The two-by-two pencil at half-integer n*q is exactly solvable.
        eps = 0.083
        g = cylinder([1.5])
        g.B[0] *= (1 + 2 * eps * np.cos(T)) ** (-0.25)
        r = solve(g, 1, density=N0, m_range=(1, 2))
        f0 = B0 / (2 * np.pi * 1e3 * R0 * np.sqrt(mu_0 * 2 * proton_mass * N0)) / 3
        assert_allclose(r.freq_khz[0], f0 / np.sqrt([1 + eps, 1 - eps]), rtol=1e-12)
        assert_allclose(r.diagonal_khz, f0)

    def test_asymmetry_and_phase_origin(self):
        g = cylinder([1.45, 1.50, 1.55])
        g.B *= 1 + 0.12 * np.cos(T) + 0.04 * np.sin(2 * T)
        g.gradpsi2 *= 1 - 0.22 * np.sin(T + 0.3) + 0.14 * np.cos(2 * T - 0.4)
        for model in ("cold", "ssw", "full"):
            opts = dict(density=N0, model=model, gamma=None if model == "cold" else 1.5)
            r = solve(g, 2, **opts)
            g.B = np.roll(g.B, 17, axis=1)
            g.gradpsi2 = np.roll(g.gradpsi2, 17, axis=1)
            rotated = solve(g, 2, **opts)
            assert_allclose(rotated.freq_khz, r.freq_khz, atol=2e-6)
            if model == "full":
                assert_allclose(r.shear_fraction.sum(axis=1), r.m.size, rtol=1e-12)
                assert_allclose(r.freq_khz[1, :2], 0)

    def test_resonances_inside_one_cell(self):
        g = cylinder([1.40, 1.60])
        g.B *= (1 + 0.1 * np.cos(T)) ** (-0.25)
        result = solve(g, 1, density=N0, m_range=(1, 2))
        scan = LowBranches(result)
        # Both native endpoints lie below this frequency, with a peak between.
        target = (result.freq_khz[:, 0].max() + scan.freq_khz[:, 0].max()) / 2
        roots = scan.crossings(target)
        self.assertEqual([rank for _, rank in roots], [1, 1])
        self.assertLess(roots[0][0], 0.5)
        self.assertGreater(roots[1][0], 0.5)
        for s, rank in roots:
            assert_allclose(scan.at(s)[rank - 1], target, atol=1e-7)
        with self.assertRaises(ValueError):
            LowBranches(solve(g, 1, density=N0, model="full", gamma=1.5))

    def test_full_against_pressure_pencil(self):
        # Check the Hermitian formulation against the coupled shear and pressure equations.
        g = cylinder([1.53])
        g.B *= 1.0 + 0.12 * np.cos(T) + 0.02 * np.sin(3 * T)
        g.gradpsi2 *= 1.0 + 0.17 * np.sin(T)
        r = solve(g, 2, density=N0, gamma=1.5, model="full", m_range=(0, 6))
        k = np.diag(2 * g.q[0] - r.m)
        Q = mu_0 * r.plasma.rho[0]
        P = mu_0 * r.plasma.gamma_p[0]
        b, u, d = g.B[0], g.gradpsi2[0], g.D[0]
        E = np.exp(1j * T[:, None] * r.m)

        def project(a):
            return E.conj().T @ (a[:, None] * E) / len(T)

        K = project(2 * g.F[0] * B0 * (-0.12 * np.sin(T) + 0.06 * np.cos(3 * T)) / b**3)
        L = project((P + b * b) * d / b**4)
        A = k @ project(u / d) @ k
        J = project(Q * d * u / b**4)
        zero = np.zeros_like(A)
        left = np.block([[A, -P * K], [zero, P * k @ k / d]])
        right = np.block([[J, zero], [Q * K, Q * L]])
        # Apply the mass inverse before diagonalization to avoid badly scaled QZ pairs.
        scaled = np.linalg.solve(right, left)
        roots = np.sort(np.linalg.eigvals(scaled).real)
        assert_allclose(r.freq_khz[0], np.sqrt(roots) / (2e3 * np.pi), rtol=2e-9, atol=1e-7)

    def test_invalid_input(self):
        g = cylinder()
        for options in (
            {},
            dict(density=0),
            dict(density=-N0),
            dict(density=N0, model="ssw"),
            dict(density=N0, pad=40),
            dict(density=N0, mass=0),
        ):
            with self.assertRaises(ValueError):
                solve(g, 4, **options)


HAS_DESC = DEMO.is_file() and PROFILE.is_file()
N4_REFERENCE = PROFILE.parents[1] / "validation" / "mas_n4.npz"


class TestFiles(unittest.TestCase):
    @unittest.skipUnless(HAS_DESC, "optional DIII-D DESC equilibrium and profile required")
    def test_desc_and_reversed_shear(self):
        g = from_gfile(DEMO, nr=65, resonant_n=4)
        self.assertAlmostEqual(g.q.min(), 2.945324, places=5)
        self.assertLess(g.info["max_rel_q_error"], 1e-4)
        self.assertTrue(np.all(np.diff(g.rho_tor) > 0))
        r = solve(g, 4, profile=PROFILE)
        self.assertEqual(r.plasma.model, "ssw")
        pair = [a for a in local_gaps(r) if a["m"] == 12]
        self.assertEqual(len(pair), 2)
        assert_allclose([a["rho_tor"] for a in pair], [0.28385, 0.57503], atol=2e-4)
        assert_allclose([a["width_kHz"] for a in pair], [31.78, 68.29], atol=0.08)
        cold = solve(g, 4, profile=PROFILE, model="cold")
        resonance = np.isclose(g.q, 3.0, rtol=0, atol=1e-10)
        self.assertEqual(resonance.sum(), 2)
        assert_allclose(cold.freq_khz[resonance, 0], 0.0, atol=1e-4)
        self.assertTrue(np.all(r.freq_khz[resonance, 0] > 10.0))
        self.assertEqual(len(plot(r, fmax=180).axes), 3)

    @unittest.skipUnless(
        HAS_DESC and N4_REFERENCE.is_file(),
        "optional DIII-D equilibrium, profiles and n=4 reference spectra required",
    )
    def test_n4_reference_spectra(self):
        with np.load(N4_REFERENCE) as ref:
            g = from_gfile(DEMO, surfaces=ref["psi"])
            for model in ["full", "ssw"]:
                r = solve(g, 4, profile=PROFILE, m_range=(9, 25), model=model)
                diff = abs(r.freq_khz - ref[model])[ref[model] < 180]
                self.assertLess(np.median(diff), 0.12)
                self.assertLess(diff.max(), 1.0)

    def test_bout_signed_pitch_transpose_and_units(self):
        # Synthetic circular surfaces, field F/R and Bp=a I/R with I constant.
        x = np.linspace(0.1, 0.7, 7)
        radius = 0.55 * np.sqrt(x)
        r = R0 + radius[:, None] * np.cos(T)
        z = radius[:, None] * np.sin(T)
        bt = -B0 * R0 / r
        bp = radius[:, None] / r
        q = B0 * R0 / np.sqrt(R0**2 - radius**2)
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "grid.nc"
            with netcdf_file(path, "w") as f:
                f.createDimension("x", len(x))
                f.createDimension("y", len(T))
                for name, values in [("Rxy", r), ("Zxy", z), ("Btxy", bt), ("Bpxy", bp)]:
                    f.createVariable(name, "d", ("y", "x"))[:] = values.T
                for name, vals in [
                    ("ShiftAngle", -q * 2 * np.pi),
                    ("psixy", 0.2 - 0.1 * x),
                    ("Ni0", np.full_like(x, N0 / 1e19)),
                ]:
                    f.createVariable(name, "d", ("x",))[:] = vals
                for name, val in [("psi_axis", 0.2), ("psi_bndry", 0.1)]:
                    f.createVariable(name, "d", ())[...] = val
            g = from_bout(path, mxg=1, density_scale=1e19)
            assert_allclose(g.psi_n, x[1:-1])
            assert_allclose(g.q_geom, q[1:-1], rtol=2e-7)
            assert_allclose(solve(g, 2).plasma.ni, N0)
            self.assertEqual(coordinate(g, "auto")[0], "psi_n")
            with self.assertRaises(ValueError):
                solve(from_bout(path), 2)

    def test_grid_hdf5_profiles(self):
        import h5py

        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "h5grid.nc"
            with h5py.File(path, "w") as h:
                shape = (4, 32)
                h["Rxy"] = np.full(shape, 2.0)
                h["Btxy"] = np.full(shape, -2.0)
                h["Bpxy"] = np.full(shape, 0.2)
                h["bxcvx"] = np.full(shape, -0.025)
                h["pressure"] = np.full(shape, 1e6)
                h["dy"] = 2 * np.pi / 32
                h["hthe"] = 0.5
                h["psi_axis"], h["psi_bndry"] = -1.0, 1.0
                h["psixy"] = np.linspace(-0.9, -0.2, 4)
                h["psi_tor"] = np.linspace(0.07, 0.75, 4)
                h["psi_tor"].attrs.update(units="1", efit_simag=-1.0, efit_sibry=0.0)
                for name, value in (("Niexp", N0), ("Neexp", N0), ("Tiexp", 1.25), ("Teexp", 1.0)):
                    h[name] = np.full(shape, value)
                    h[name].attrs["units"] = "keV" if name.startswith("T") else "m^-3"
            g = from_bout(path)
            assert_allclose(g.q, 2.5)
            assert_allclose(g.psi_n, np.linspace(0.1, 0.8, 4))
            assert_allclose(g.rho_tor**2, np.linspace(0.07, 0.75, 4))
            result = solve(g, 1)
            self.assertEqual(result.plasma.model, "ssw")
            assert_allclose(result.plasma.gamma_p, N0 * (1750 * 1.25 + 1000) * 1.602176634e-19)

            # A constant c isolates the pressure shift. For the m=nq harmonic
            # the bending term vanishes, even if the pressure term is nonzero.
            assert_allclose(g.bxcvx, -0.025)
            for gamma in (None, 5 / 3):
                s = solve(g, 2, model="bout", gamma=gamma)
                gp = N0 * 1.602176634e-19 * (3187.5 if gamma is None else gamma * 2250)
                assert_allclose(s.plasma.gamma_p, gp)
                assert_allclose(s.plasma.rho, 2 * proton_mass * N0)
                self.assertEqual(s.freq_khz.shape, (4, len(s.m)))
                omega2 = (
                    4
                    * gp
                    * 0.025**2
                    / ((2 * proton_mass * N0) * (2 * 0.2) ** 2 * (1 + mu_0 * gp / 4.04))
                )
                assert_allclose(s.freq_khz[:, 0], np.sqrt(omega2) / (2e3 * np.pi))
            for opts in (dict(density=N0), dict(profile="not_used.csv")):
                with self.assertRaises(ValueError):
                    solve(g, 2, model="bout", **opts)
            g.bxcvx = None
            with self.assertRaisesRegex(ValueError, "bxcvx"):
                solve(g, 2, model="bout")


if __name__ == "__main__":
    unittest.main()
