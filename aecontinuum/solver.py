"""Local ideal-MHD continuum in axisymmetry, with a Fourier basis on each surface."""
from dataclasses import dataclass
import warnings

import numpy as np
from scipy.constants import mu_0
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from scipy.linalg import eigh, solve as linear_solve

from .geometry import Geometry
from .profiles import Plasma, plasma


@dataclass
class Spectrum:
    geometry: Geometry
    plasma: Plasma
    n: int
    m: np.ndarray
    freq_khz: np.ndarray  # columns sorted in ascending frequency at each radius
    dominant_m: np.ndarray  # largest Fourier amplitude in the shear variable
    shear_fraction: np.ndarray  # fraction of the mass norm in the shear channel
    diagonal_khz: np.ndarray  # uncoupled, one column per input m (cold or SSW)


def _modes(q, n, m_range, pad, ntheta):
    if int(n) != n or int(pad) != pad or pad < 1:
        raise ValueError("n must be an integer and pad a positive integer")
    resonant = abs(n) * q
    if m_range is None:
        low = int(np.floor(resonant.min())) - pad
        high = int(np.ceil(resonant.max())) + pad
    else:
        low, high = m_range
        if int(low) != low or int(high) != high or high <= low:
            raise ValueError("Supply increasing integer limits for m")
        if low > resonant.min() or high < resonant.max():
            warnings.warn("m range omits resonances. Low branches may be missing.", stacklevel=2)
    if 2 * (high - low) >= ntheta:
        raise ValueError(f"Increase --ntheta to at least {2*(high-low)+1} for this m bandwidth")
    return np.arange(low, high + 1, dtype=int)


def _derivative(values):
    """d/d theta_B on an equally spaced, endpoint-exclusive periodic grid."""
    count = values.size
    k = np.fft.fftfreq(count, 1 / count)
    return np.fft.ifft(1j * k * np.fft.fft(values)).real


def _matrices(g, p, i, k, diff):
    """Assemble the two Fourier matrices on surface i in SI units, with k = |n| q - m."""

    def matrix(values):
        return (np.fft.fft(values) / values.size)[diff]

    b, gpp = g.B[i], g.gradpsi2[i]
    D, F = g.D[i], g.F[i]
    inertia, Pi = mu_0 * p.rho[i], mu_0 * p.gamma_p[i]
    H = gpp / D
    J = inertia * D * gpp / b**4
    A = (k[:, None] * matrix(H)) * k[None, :]
    M = matrix(J)
    if p.model == "cold":
        return A, M
    # In elm-pb, both curvature terms use c = (b x kappa).grad(psi).
    # In the continuum limit K = 2 D c / B^3, up to a sign lost in K^2.
    if p.model == "bout":
        K = 2 * D * g.bxcvx[i] / b**3
    else:
        K = 2 * F * _derivative(b) / b**3
    L = (Pi + b * b) * D / b**4
    if p.model in ("ssw", "bout"):
        return A + matrix(Pi * K**2 / L), M

    # Eliminate the pressure variable via L p = diag(k) x - K phi.
    # This Hermitian form keeps acoustic branches, including at k_m = 0.
    size = k.size
    coupling = np.hstack((-matrix(K), np.diag(k)))
    block = Pi * coupling.conj().T @ linear_solve(matrix(L), coupling, assume_a="pos")
    block[:size, :size] += A
    mass = np.zeros_like(block)
    mass[:size, :size] = M
    mass[size:, size:] = inertia * D * np.eye(size)
    return block, mass


def solve(
    geometry,
    n,
    *,
    model="auto",
    profile=None,
    density=None,
    mass=2.0,
    gamma=None,
    m_range=None,
    pad=8,
):
    """Compute positive local frequencies. No radial boundary condition or global mode."""
    g = geometry
    p = plasma(g, model=model, density=density, profile=profile, mass=mass, gamma=gamma)
    m = _modes(g.q, n, m_range, pad, g.B.shape[1])
    diff = m[:, None] - m[None, :]
    size = m.size
    count = size * (2 if p.model == "full" else 1)
    freq = np.empty((len(g.q), count))
    dominant = np.empty(freq.shape, dtype=int)
    fraction = np.ones_like(freq)
    diagonal = np.empty((len(g.q), 0 if p.model == "full" else size))
    for i, q in enumerate(g.q):
        A, M = _matrices(g, p, i, abs(n) * q - m, diff)
        values, vectors = eigh(A, M, driver="gvd")
        if not np.isfinite(values).all() or values[0] < -1e-11 * values[-1]:
            raise ArithmeticError(f"Invalid continuum eigenvalues at psi_n={g.psi_n[i]}")
        freq[i] = np.sqrt(np.maximum(values, 0)) / (2e3 * np.pi)
        # A resonant column is exactly null in cold MHD. In the full pencil
        # both the resonant shear and the acoustic root are null.
        if np.min(abs(abs(n) * q - m)) < 1e-12 and p.model in ("cold", "full"):
            freq[i, : 2 if p.model == "full" else 1] = 0.0
        phi = vectors[:size]
        dominant[i] = m[np.argmax(np.abs(phi), axis=0)]
        if p.model == "full":
            shear = np.sum(phi.conj() * (M[:size, :size] @ phi), axis=0).real
            fraction[i] = np.clip(shear, 0, 1)
        else:
            diagonal[i] = np.sqrt(A.diagonal().real / M.diagonal().real) / (2e3 * np.pi)
    return Spectrum(g, p, int(n), m, freq, dominant, fraction, diagonal)


def _crossing_frequencies(r, s, half):
    """Interpolate at fixed k, never across the cusp of a sorted branch.

    Each nearby local matrix uses exactly the crossing pitch (m+1/2).
    Only the smoothly varying geometry and plasma parameters differ.
    This also avoids interpolating complex Fourier phases between contours.
    """
    g = r.geometry
    pos = np.searchsorted(g.psi_n, s)
    idx = np.arange(max(pos - 2, 0), min(pos + 2, len(g.q)))
    diff = r.m[:, None] - r.m[None, :]
    k = half - r.m
    values = []
    for i in idx:
        A, M = _matrices(g, r.plasma, i, k, diff)
        roots = eigh(A, M, eigvals_only=True, subset_by_index=[0, 1])
        values.append(np.sqrt(np.maximum(roots, 0)) / (2e3 * np.pi))
    return PchipInterpolator(g.psi_n[idx], values)(s)


def _crossings(pitch, target):
    """Count a root on a sample once. A flat resonant interval has no isolated crossing."""
    x = pitch.x
    delta = pitch(x) - target
    delta[np.abs(delta) < 1e-12] = 0.0
    at = delta == 0
    isolated = at & ~np.r_[False, at[:-1]] & ~np.r_[at[1:], False]
    yield from x[isolated]
    for i in np.flatnonzero(delta[:-1] * delta[1:] < 0):
        yield brentq(lambda s: pitch(s) - target, x[i], x[i + 1])


def local_gaps(result):
    """Lowest branch separation at adjacent-m crossings of the shear-only models."""
    g, n = result.geometry, abs(result.n)
    if result.plasma.model == "full" or len(g.q) < 2 or n == 0:
        return []
    pitch = PchipInterpolator(g.psi_n, n * g.q)
    rho = PchipInterpolator(g.psi_n, g.rho_tor) if np.isfinite(g.rho_tor).all() else None
    gaps = []
    for m in result.m[:-1]:
        for s in _crossings(pitch, m + 0.5):
            lower, upper = _crossing_frequencies(result, s, m + 0.5)
            if abs(upper - lower) < 1e-11 * upper:
                upper = lower
            gaps.append(
                dict(
                    m=int(m),
                    m_next=int(m + 1),
                    psi_n=float(s),
                    rho_tor=float(rho(s)) if rho is not None else None,
                    q=float((m + 0.5) / n),
                    lower_kHz=float(lower),
                    upper_kHz=float(upper),
                    width_kHz=float(upper - lower),
                )
            )
    return sorted(gaps, key=lambda gap: gap["psi_n"])
