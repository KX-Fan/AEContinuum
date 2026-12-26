"""Reconstruct closed flux surfaces in SI units and sample a Boozer angle."""
from dataclasses import dataclass, field
from pathlib import Path
import re
import warnings

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator, RectBivariateSpline


@dataclass
class Geometry:
    psi_n: np.ndarray
    rho_tor: np.ndarray  # NaN when a partial domain has no global mapping
    q: np.ndarray  # positive pitch convention
    q_geom: np.ndarray
    F: np.ndarray  # |R B_phi|, T m
    D: np.ndarray  # |q F| + integral(Bp dl)/(2 pi), T m
    B: np.ndarray  # |B|(surface, theta_B), T
    gradpsi2: np.ndarray  # |grad psi|^2, (T m)^2
    pressure: np.ndarray | None = None
    profiles: dict = field(default_factory=dict)
    info: dict = field(default_factory=dict)
    bxcvx: np.ndarray | None = None  # (b x kappa) . grad(psi), T, on theta_B


def _surface(r, bp, bt, dl, ntheta, q=None, bxcvx=None):
    """dl is the local arc-length element per uniform sample, not a chord."""
    bp, bt = np.abs(bp), np.abs(bt)
    if any(not np.all(np.isfinite(a) & (a > 0)) for a in (r, bp, bt, dl)):
        raise ValueError("Invalid R, field, or arc element. Exclude axis and separatrix.")
    F = np.mean(r * bt)
    if np.max(np.abs(r * bt / F - 1)) > 0.03:
        raise ValueError("R*Bt is not a flux function. Check grid orientation and units.")
    qgeom = np.sum(bt * dl / (r * bp)) / (2 * np.pi)
    q = qgeom if q is None else abs(q)
    if not np.isfinite(q) or q <= 0:
        raise ValueError("Invalid safety factor")
    D = F * q + np.sum(bp * dl) / (2 * np.pi)
    b2 = bp**2 + bt**2
    # d theta_B proportional to B^2 dl/Bp. Integrate the periodic interpolant
    # over each interval, then resample with the endpoint excluded.
    weight = b2 * dl / bp
    t = np.arange(r.size + 1)
    angle = CubicSpline(t, np.r_[weight, weight[0]], bc_type="periodic").antiderivative()(t)
    angle /= angle[-1]
    if np.any(np.diff(angle) <= 0):
        raise ValueError("Unresolved Boozer coordinate. Increase poloidal resolution.")
    samples = np.column_stack((np.sqrt(b2), (r * bp) ** 2))
    if bxcvx is not None:
        # Keep the signed geodesic curvature on the same angle grid as B.
        samples = np.column_stack((samples, bxcvx))
    values = CubicSpline(angle, np.vstack((samples, samples[0])), bc_type="periodic")(
        np.arange(ntheta) / ntheta
    )
    if np.any(values[:, :2] <= 0):
        raise ValueError("Poloidal grid too coarse to interpolate B or |grad psi|.")
    return q, qgeom, F, D, *values.T


def _assemble(psi, rho, rows, pressure, info, profiles=None):
    q, qgeom, F, D, B, grad, *curvature = map(np.asarray, zip(*rows))
    err = np.abs(qgeom / q - 1)
    peak = int(err.argmax())
    info["max_rel_q_error"] = float(err[peak])
    message = (
        f"Pitch integral disagrees with q by {err[peak]:.2%} at "
        f"psi_n={psi[peak]:.5g}. Check units, topology and boundary resolution."
    )
    if err[peak] > 0.05:
        raise ValueError(message)
    if err[peak] > 0.005:
        warnings.warn(message, stacklevel=2)
    return Geometry(
        psi,
        rho,
        q,
        qgeom,
        F,
        D,
        B,
        grad,
        pressure,
        profiles or {},
        info,
        bxcvx=curvature[0] if curvature else None,
    )


@dataclass
class GEQDSK:
    R: np.ndarray
    Z: np.ndarray
    axis: tuple
    simag: float
    sibry: float
    F: np.ndarray
    pressure: np.ndarray
    psi: np.ndarray
    q: np.ndarray


def read_geqdsk(path):
    """Read the standard G-EQDSK records through qpsi, including adjacent signs."""
    with Path(path).open(encoding="ascii", errors="replace") as stream:
        header = stream.readline()
        # EFIT uses A48,3I4. A pair of four-digit dimensions can touch.
        tail = header.rstrip("\r\n")
        if len(tail) == 60 and all(
            s.strip().isdigit() for s in (tail[48:52], tail[52:56], tail[56:])
        ):
            nw, nh = int(tail[52:56]), int(tail[56:])
        else:
            dims = re.findall(r"\d+", header)
            if len(dims) < 2:
                raise ValueError("Expected G-EQDSK header ending in nw nh")
            nw, nh = map(int, dims[-2:])
        if min(nw, nh) < 4:
            raise ValueError("Invalid G-EQDSK dimensions")
        count = 20 + nw * (5 + nh)
        values = []
        number = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?")
        for line in stream:
            line = line.rstrip("\r\n").replace("D", "E").replace("d", "e")
            # The usual 5E16.9 format can concatenate even two positive fields.
            try:
                if len(line) % 16 or not line:
                    raise ValueError
                row = [float(line[i : i + 16]) for i in range(0, len(line), 16)]
            except ValueError:
                row = [float(x) for x in number.findall(line)]
            values.extend(row)
            if len(values) >= count:
                break
    if len(values) < count:
        raise ValueError(f"Truncated GEQDSK, expected {count} numbers, found {len(values)}")
    a = np.asarray(values[:count])
    dr, dz, _, left, zmid, ra, za, simag, sibry = a[:9]
    if not np.isfinite(a).all() or simag == sibry or min(dr, dz) <= 0:
        raise ValueError("Non-finite or degenerate equilibrium")
    start = 20 + 4 * nw
    return GEQDSK(
        np.linspace(left, left + dr, nw),
        zmid + np.linspace(-dz / 2, dz / 2, nh),
        (ra, za),
        simag,
        sibry,
        a[20 : 20 + nw],
        a[20 + nw : 20 + 2 * nw],
        a[start : start + nw * nh].reshape(nh, nw),
        a[-nw:],
    )


def _closed_curve(lines, axis):
    from matplotlib.path import Path as Curve

    candidates = []
    for xy in lines:
        if len(xy) < 6 or np.linalg.norm(xy[0] - xy[-1]) > 1e-9:
            continue
        if Curve(xy).contains_point(axis):
            r, z = xy.T
            area = abs(r[1:] @ z[:-1] - r[:-1] @ z[1:])
            candidates.append((area, xy))
    if not candidates:
        raise ValueError("No resolved closed flux contour surrounding the magnetic axis")
    return min(candidates, key=lambda item: item[0])[1]


def _trace(xy, psi, target, F, npoints):
    """Spline the polygon in arc length, then project back onto psi(R,Z)=target."""
    dist = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(xy, axis=0), axis=1))]
    keep = np.r_[True, np.diff(dist) > 1e-12]
    loop = xy[keep].copy()
    loop[-1] = loop[0]
    u = np.arange(npoints) / npoints
    r, z = CubicSpline(dist[keep] / dist[keep][-1], loop, bc_type="periodic")(u).T
    for _ in range(3):
        gr = psi.ev(r, z, dx=1)
        gz = psi.ev(r, z, dy=1)
        shift = (psi.ev(r, z) - target) / (gr**2 + gz**2)
        r -= shift * gr
        z -= shift * gz
    if np.max(np.abs(psi.ev(r, z) - target)) > 1e-9 * max(1.0, abs(target)):
        raise ValueError("Flux projection failed")
    bp = np.hypot(psi.ev(r, z, dx=1), psi.ev(r, z, dy=1)) / r
    dl = _arc_element(r, z)
    return r, bp, F / r, dl


def _arc_element(r, z):
    points = np.column_stack((r, z))
    t = np.arange(len(r) + 1)
    curve = CubicSpline(t, np.vstack([points, points[0]]), bc_type="periodic")
    return np.linalg.norm(curve(t[:-1], 1), axis=1)


def from_gfile(path, *, nr=513, ntheta=256, bounds=(0.01, 0.98), surfaces=None, resonant_n=None):
    """Sample specified normalized poloidal fluxes or an evenly spaced interval."""
    import contourpy

    eq = read_geqdsk(path)
    s = np.linspace(*bounds, nr) if surfaces is None else np.asarray(surfaces, float)
    if (
        s.ndim != 1
        or not s.size
        or np.any(np.diff(s) <= 0)
        or not np.all((s > 0) & (s < 1))
        or ntheta < 16
    ):
        raise ValueError("Need increasing 0 < psi_n < 1 and ntheta >= 16")
    grid = np.linspace(0.0, 1.0, eq.q.size)
    if np.any(eq.q * eq.q[0] <= 0):
        raise ValueError("Zero or changing q sign is unsupported")
    qfit = CubicSpline(grid, np.abs(eq.q))
    if resonant_n is not None and surfaces is None:
        # Supplement the base mesh with integer/half-integer pitch surfaces
        # and shear reversals. Both roots of a reversed-shear resonance matter.
        extrema = qfit.derivative().roots(extrapolate=False)
        extra = [extrema]
        if resonant_n:
            nq = 2 * abs(resonant_n) * np.abs(eq.q)
            for twice in range(int(np.floor(nq.min())), int(np.ceil(nq.max())) + 1):
                extra.append(qfit.solve(twice / (2 * abs(resonant_n)), extrapolate=False))
        extra = np.concatenate(extra)
        s = np.sort(np.r_[s, extra[(extra > s[0]) & (extra < s[-1])]])
        s = s[np.r_[True, np.diff(s) > 1e-10]]
    flux = qfit.antiderivative()
    rho = np.sqrt(flux(s) / flux(1.0))
    F = CubicSpline(grid, eq.F)(s)
    pressure = PchipInterpolator(grid, eq.pressure)(s)
    gen = contourpy.contour_generator(x=eq.R, y=eq.Z, z=eq.psi, line_type="Separate")
    psi = RectBivariateSpline(eq.R, eq.Z, eq.psi.T)
    rows = []
    q_values = qfit(s)
    if np.any(q_values <= 0):
        raise ValueError("Invalid G-EQDSK safety-factor interpolation")
    for level, f, q in zip(s, F, q_values):
        target = eq.simag + level * (eq.sibry - eq.simag)
        try:
            xy = _closed_curve(gen.lines(target), eq.axis)
            samples = _trace(xy, psi, target, f, max(512, 2 * ntheta))
            rows.append(_surface(*samples, ntheta, q))
        except ValueError as exc:
            raise ValueError(f"psi_n={level:.7g}: {exc}") from exc
    return _assemble(
        s,
        rho,
        rows,
        pressure,
        {
            "input": str(path),
            "format": "GEQDSK",
            "psi_axis": eq.simag,
            "psi_edge": eq.sibry,
            "q_source": "abs(qpsi)",
            "rho_source": "integral of abs(qpsi) over global psi_n",
        },
    )
