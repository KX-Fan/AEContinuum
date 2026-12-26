"""Locate low-frequency shear resonances between sampled flux surfaces."""
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq, minimize_scalar

from .solver import _crossing_frequencies, _crossings


class LowBranches:
    """Sample the two lowest shear branches, resolving narrow adjacent-m gaps.

    Each added point is solved at its interpolated pitch on neighboring
    surfaces. Only the slowly varying frequency at fixed pitch is interpolated.
    No independent acoustic roots or higher gaps are searched here.
    """

    def __init__(self, spectrum, max_pitch_step=0.025):
        if spectrum.plasma.model == "full":
            raise ValueError("LowBranches requires a shear-only model")
        g = spectrum.geometry
        x = g.psi_n
        if len(x) < 2 or not np.isfinite(max_pitch_step) or max_pitch_step <= 0:
            raise ValueError("Need multiple surfaces and positive max_pitch_step")
        self.spectrum = spectrum
        nq = abs(spectrum.n) * g.q
        self.pitch = PchipInterpolator(x, nq)
        self.radius = PchipInterpolator(x, g.rho_tor) if np.isfinite(g.rho_tor).all() else None
        steps = np.ceil(abs(np.diff(nq)) / max_pitch_step).astype(int)
        extra = [np.linspace(x[i], x[i + 1], k + 1)[1:-1] for i, k in enumerate(steps) if k > 1]
        for h in np.arange(np.ceil(2 * nq.min()), np.floor(2 * nq.max()) + 1) / 2:
            extra.append(list(_crossings(self.pitch, h)))
        self.psi_n = np.unique(np.concatenate([x, *extra]))
        native = np.isin(self.psi_n, x)
        self.freq_khz = np.empty((len(self.psi_n), 2))
        self.freq_khz[native] = spectrum.freq_khz[:, :2]
        for i in np.flatnonzero(~native):
            self.freq_khz[i] = self.at(self.psi_n[i])

    def at(self, psi):
        """Re-evaluate the lowest two frequencies at a specified psi_N."""
        if not self.pitch.x[0] <= psi <= self.pitch.x[-1]:
            raise ValueError("Requested surface outside the native domain")
        return _crossing_frequencies(self.spectrum, psi, float(self.pitch(psi)))

    def peak(self, index, branch=0):
        """Refine a sampled local maximum bracketed by two neighboring points."""
        x = self.psi_n
        if not 0 < index < len(x) - 1 or branch not in (0, 1):
            raise ValueError("Need an interior sample and branch 0 or 1")
        peak = minimize_scalar(
            lambda s: -self.at(s)[branch],
            method="bounded",
            bounds=(x[index - 1], x[index + 1]),
            options={"xatol": 1e-11},
        )
        return peak.x, -peak.fun

    def crossings(self, khz):
        """Isolated crossings of either low branch, returned as (psi_N, rank).

        The rank starts at one. An additional check of near-tangent sampled
        extrema handles two roots inside one native radial interval.
        """
        if not np.isfinite(khz) or khz <= 0:
            raise ValueError("Expected a finite, positive cyclic frequency in kHz")
        roots = []
        for j, f in enumerate(self.freq_khz.T):
            x = self.psi_n
            extra = []
            for sign in (1, -1):
                v = sign * (f - khz)
                for i in (
                    np.flatnonzero((v[1:-1] > v[:-2]) & (v[1:-1] >= v[2:]) & (v[1:-1] < 0)) + 1
                ):
                    # A local maximum below the trial level may be under-sampled.
                    if sign == 1:
                        s, value = self.peak(i, j)
                    else:
                        t = minimize_scalar(
                            lambda y: self.at(y)[j],
                            method="bounded",
                            bounds=(x[i - 1], x[i + 1]),
                            options={"xatol": 1e-11},
                        )
                        s, value = t.x, t.fun
                    if sign * (value - khz) >= 0:
                        extra.append((s, value))
            if extra:
                loc, val = np.array(extra).T
                order = np.argsort(np.r_[x, loc])
                x, f = np.r_[x, loc][order], np.r_[f, val][order]
            delta = f - khz
            exact = delta == 0
            isolated = exact & ~np.r_[False, exact[:-1]] & ~np.r_[exact[1:], False]
            roots.extend((float(s), j + 1) for s in x[isolated])
            for i in np.flatnonzero(delta[1:] * delta[:-1] < 0):
                s = brentq(lambda z: self.at(z)[j] - khz, x[i], x[i + 1])
                roots.append((s, j + 1))
        return sorted(roots)
