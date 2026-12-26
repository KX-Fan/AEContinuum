"""Reproduce the n=6 DIII-D GTC grid resonance check. Run from the project root."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from scipy.constants import mu_0, proton_mass
from scipy.interpolate import PchipInterpolator
from scipy.linalg import eigh

from aecontinuum import LowBranches, from_bout, solve
from aecontinuum.bout import _read
from aecontinuum.plot import _style, INK, BLUE, GREY, ORANGE

GRID = Path("grid_file/RSAE_d3d159243_x516_y64_psi0.02_0.65_GTC.grid.nc")
OUT = Path("results/bout_gtc_n6")
ENVELOPE = Path("examples/rsae_n6_envelope.npz")
TARGET = 80.0
TEAL, MAGENTA = "#007B6E", "#8F5086"


def verify_grid(g, spec):
    fields, _ = _read(GRID, "ShiftAngle psi_tor Niexp Neexp Tiexp Teexp".split())
    ni, ne, ti, te = [fields[k][2:-2, 0] for k in ("Niexp", "Neexp", "Tiexp", "Teexp")]
    for calc, reference in [
        (spec.plasma.rho, 2 * proton_mass * ni),
        (spec.plasma.gamma_p, ne * te + 1.75 * ni * ti),
        (g.q, abs(fields["ShiftAngle"][2:-2]) / (2 * np.pi)),
        (g.rho_tor, np.sqrt(fields["psi_tor"][2:-2, 0])),
    ]:
        np.testing.assert_allclose(calc, reference, rtol=2e-13, atol=0)
    with np.load(OUT / "continuum.npz", allow_pickle=False) as saved:
        for k, ref in [
            ("freq_kHz", spec.freq_khz),
            ("ni_m3", ni),
            ("ne_m3", ne),
            ("Ti_J", ti),
            ("Te_J", te),
            ("gamma_p_Pa", spec.plasma.gamma_p),
            ("rho_kg_m3", spec.plasma.rho),
        ]:
            np.testing.assert_allclose(saved[k], ref, rtol=1e-10, atol=0)


def native_check(spec):
    """Independent C2 check on the 64 original field-aligned points.

    Impose the twist directly on the Fourier envelope in y. Project on
    smooth modes to exclude the extra Nyquist null of a centered derivative.
    This checks the local principal part, not a full time-stepping simulation.
    """
    v, _ = _read(GRID, "Bxy Bpxy Rxy hthe dy bxcvx".split())
    g, p = spec.geometry, spec.plasma
    ny = v["Bxy"].shape[1]
    dy = 2 * np.pi / ny
    y = dy * np.arange(ny)[:, None]
    pairs = []
    for i, q in enumerate(g.q):
        ix = i + g.info["first_x"]
        B, Bp, R, ht, delta, c = (v[k][ix] for k in ("Bxy", "Bpxy", "Rxy", "hthe", "dy", "bxcvx"))
        G = (R * Bp) ** 2
        W = B**2 * ht * delta / Bp
        Pi = mu_0 * p.gamma_p[i]
        pitch = abs(spec.n) * q
        k = pitch - np.rint(pitch) - np.arange(-12, 13)
        E = np.exp(1j * y * k)
        dE = 1j * np.sin(k * dy) / dy * E

        def project(basis, coeff):
            return basis.conj().T @ (coeff[:, None] * basis)

        M = project(E, W * mu_0 * p.rho[i] * G / B**4)
        A = project(dE, G * dy**2 / W) + project(
            E, W * 4 * Pi * c**2 / (B**4 * (1 + Pi / B**2))
        )
        pairs.append(np.sqrt(eigh(A, M, eigvals_only=True, subset_by_index=(0, 1))) / (2e3 * np.pi))
    return np.asarray(pairs)


def diagnostics(label, scan, rho, amp, freqs):
    g = scan.spectrum.geometry
    rows = []
    for f in freqs:
        for psi, rank in scan.crossings(f):
            y = float(scan.radius(psi))
            val = scan.at(psi)[rank - 1]
            np.testing.assert_allclose(val, f, atol=1e-6, rtol=0)
            row = dict(
                model=label,
                f_kHz=f,
                rank=rank,
                rho_tor=y,
                psi_n=psi,
                q=float(scan.pitch(psi) / 6),
                grid_x=np.interp(psi, g.psi_n, np.arange(len(g.q)) + g.info["first_x"]),
            )
            for m, u in amp.items():
                row[f"abs_phi{m}_pct_of_peak18"] = 100 * np.interp(y, rho, u)
            rows.append(row)
    return rows


def write_table(path, rows):
    with path.open("w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)


def plot_check(scan, rho, amp, roots, peak, half):
    g = scan.spectrum.geometry
    qm = g.rho_tor[g.q.argmin()]
    xp, fp = peak
    fig = Figure(figsize=(12.3, 7.0), facecolor="white")
    fig.text(
        0.077,
        0.933,
        "DIII-D #159243    /    n = 6    ·    80 kHz resonance check",
        color=INK,
        weight="bold",
        fontsize=17,
    )
    fig.text(
        0.077,
        0.888,
        "BOUT++ GTC grid   ·   Coupled shear Alfvén branches   ·   Geodesic compression, no parallel sound",
        color=GREY,
        fontsize=11,
    )
    left, right = 0.077, 0.671
    main = fig.add_axes([left, 0.466, 0.51, 0.32])
    tail = fig.add_axes([right, 0.466, 0.295, 0.32])
    env = fig.add_axes([left, 0.132, 0.51, 0.235], sharex=main)
    close = fig.add_axes([right, 0.132, 0.295, 0.235], sharex=tail)
    for ax in (main, tail, env, close):
        _style(ax)
        ax.tick_params(labelsize=9)
    main.set_title(
        "Mode location and continuum", loc="left", pad=12, fontsize=12, color=INK, weight="bold"
    )
    tail.set_title(
        "Inner tail   /   m = 18, 19", loc="left", pad=12, fontsize=12, color=INK, weight="bold"
    )
    main.set_xlim(0.16, 0.592)
    main.set_ylim(30, 176)
    main.set_xticks([0.2, 0.25, 0.30, 0.35, 0.4, 0.45, 0.5, 0.55])
    main.set_yticks([40, 60, 80, 100, 120, 140, 160])
    tail.set_xlim(0.302, 0.336)
    tail.set_ylim(71, 85.2)
    tail.set_xticks([0.305, 0.310, 0.315, 0.320, 0.325, 0.330, 0.335])
    tail.set_yticks([72, 74, 76, 78, 80, 82, 84])
    for ax in (main, env):
        ax.axvspan(*half, color=TEAL, alpha=0.08, lw=0, zorder=0)
        ax.axvline(qm, color=TEAL, lw=1.05, ls=(0, (3, 3)), zorder=1)
    # Draw the sub-cell maximum with the same fixed-pitch solves used for the roots.
    zoom_psi = np.interp([0.301, 0.337], g.rho_tor, g.psi_n)
    zoom_psi = np.linspace(*zoom_psi, 160)
    x = scan.radius(scan.psi_n)
    for ax in (main, tail):
        ax.tick_params(labelbottom=False)
        ax.set_ylabel("Frequency (kHz)", fontsize=10, color=INK)
        ax.axhline(TARGET, color=ORANGE, ls=(0, (5, 3)), lw=1.5)
        ax.scatter(
            roots[2:],
            np.full_like(roots[2:], TARGET),
            color=ORANGE,
            edgecolors="white",
            s=43,
            zorder=5,
            lw=0.85,
        )
    main.plot(x, scan.freq_khz, color=BLUE, lw=1.85)
    tail.plot(scan.radius(zoom_psi), [scan.at(s)[0] for s in zoom_psi], color=BLUE, lw=1.85)
    main.scatter(roots[:2], [TARGET] * 2, color="white", edgecolors=ORANGE, s=25, lw=1.2, zorder=5)
    main.text(0.585, 84, "80 kHz", color=ORANGE, ha="right", size=10)
    main.text(
        qm - 0.008, 104, rf"$q_{{\min}} = {g.q.min():.4f}$", color=TEAL, ha="right", fontsize=10
    )
    main.plot(qm, TARGET, "D", ms=6, mec="white", mfc=TEAL, zorder=5)
    for f, offset in zip(scan.spectrum.freq_khz[g.q.argmin(), :2], (4, -12)):
        main.plot(qm, f, "o", ms=5, mec="white", mfc=BLUE)
        main.text(qm + 0.008, f + offset, f"{f:.2f} kHz", color=BLUE, fontsize=9)
    tail.scatter(g.rho_tor, scan.spectrum.freq_khz[:, 0], s=13, c=BLUE, zorder=3)
    tail.text(
        xp, fp + 0.87, f"Peak  {fp:.2f} kHz", ha="center", color=BLUE, weight="bold", fontsize=10
    )
    for j, y in enumerate(roots[-2:]):
        for ax in (tail, close):
            ax.axvline(
                y,
                ymax=0.62 if ax is tail else 1,
                color=ORANGE,
                alpha=0.55,
                lw=1.05,
                ls=(0, (2, 3)),
                zorder=1,
            )
        tail.text(
            y + (0.00065 if j == 0 else -0.00065),
            77.7,
            f"{y:.4f}",
            color=ORANGE,
            ha="left" if j == 0 else "right",
            fontsize=9.5,
        )
    env.set_ylim(0, 110)
    close.set_ylim(0, 17)
    for ax in (env, close):
        ax.set_xlabel(r"$\rho_{\rm tor}=\sqrt{\Phi_N}$", fontsize=12, color=INK)
        ax.set_ylabel(r"$|\phi_m|$  (% of peak $|\phi_{18}|$)", color=INK, fontsize=10)
        for m, c in [(18, TEAL), (19, MAGENTA)]:
            ax.plot(rho, 100 * amp[m], lw=2.1, color=c, label=f"m = {m}")
        for y in roots[-2:]:
            ax.scatter(
                y,
                100 * np.interp(y, rho, amp[18]),
                color=ORANGE,
                edgecolors="white",
                s=33,
                zorder=4,
            )
    env.legend(loc="upper left", frameon=False, fontsize=9)
    env.set_title(
        "Archived potential harmonics", loc="left", color=INK, fontsize=11, pad=8, weight="bold"
    )
    close.set_title(
        "m = 18 amplitude at the crossings",
        loc="left",
        color=INK,
        fontsize=11,
        pad=8,
        weight="bold",
    )
    for j, y in enumerate(roots[-2:]):
        val = 100 * np.interp(y, rho, amp[18])
        close.text(
            y - 0.0006,
            val + (2.75 if j == 0 else 0.8),
            f"{val:.2f}%",
            ha="right",
            fontsize=10,
            color=ORANGE,
            weight="bold",
        )
    fig.text(
        0.077,
        0.027,
        "Shading marks the half-maximum interval of the archived m = 18 harmonic.   Open circles mark the under-resolved pair near the inner boundary.",
        fontsize=9,
        color=GREY,
    )
    for ext in ("png", "svg"):
        fig.savefig(OUT / f"resonance_80kHz.{ext}", dpi=200)


def main():
    g = from_bout(GRID, mxg=2, ntheta=256)
    s = solve(g, 6, model="bout", pad=12)
    verify_grid(g, s)
    with np.load(ENVELOPE, allow_pickle=False) as a:
        rho = a["rho_tor"]
        np.testing.assert_allclose(rho, g.rho_tor, rtol=2e-13)
        amp = dict(zip(a["m"], a["abs_phi_over_peak18"].T))
        provenance = str(a["source_sha256"])
    half = PchipInterpolator(rho, amp[18]).solve(0.5, extrapolate=False)
    scan = LowBranches(s)
    rows = diagnostics("bout_GK", scan, rho, amp, [TARGET])
    roots = np.array([u["rho_tor"] for u in rows])
    write_table(OUT / "crossings_80kHz.csv", rows)
    rows += diagnostics("bout_GK", scan, rho, amp, [77.5, 79.42, 81.0, 82.0])
    x = scan.radius(scan.psi_n)
    i = np.argmax(np.where((x > 0.30) & (x < 0.34), scan.freq_khz[:, 0], -np.inf))
    psi0, f0 = scan.peak(i)
    peak = (float(scan.radius(psi0)), float(f0))
    core = (rho >= half[0]) & (rho <= half[1])
    checks = {
        "grid_sha256": hashlib.sha256(GRID.read_bytes()).hexdigest(),
        "archive_Pm_x_n6_sha256": provenance,
        "rho_peak18": float(rho[amp[18].argmax()]),
        "rho_half_height18": half.tolist(),
        "max_first_min_second_kHz_in_half_height": [
            s.freq_khz[core, 0].max(),
            s.freq_khz[core, 1].min(),
        ],
        "rho_peak_inner_18_19": peak[0],
        "f_peak_inner_18_19_kHz": peak[1],
    }
    data = {
        "rho_tor": x,
        "psi_n": scan.psi_n,
        "q": scan.pitch(scan.psi_n) / 6,
        "rho_native": rho,
        "m": np.array(list(amp)),
        "archived_abs_phi_over_peak18": np.array(list(amp.values())).T,
    }
    native = native_check(s)
    data["native_C2_kHz"] = native
    tail = (rho >= 0.31) & (rho <= 0.33)
    checks["native_y_C2"] = {
        "max_delta_first_kHz_rho_0.31_to_0.33": float(
            np.max(abs(native[tail, 0] - s.freq_khz[tail, 0]))
        ),
        "at_qmin_kHz": native[g.q.argmin()].tolist(),
    }
    for name, r in [
        ("bout_GK", scan),
        ("bout_5over3", LowBranches(solve(g, 6, model="bout", gamma=5 / 3, pad=12))),
        ("cold", LowBranches(solve(g, 6, model="cold", pad=12))),
    ]:
        np.testing.assert_array_equal(r.psi_n, scan.psi_n)
        if name != "bout_GK":
            rows += diagnostics(name, r, rho, amp, [TARGET])
        checks[name] = {
            "at_qmin_kHz": r.spectrum.freq_khz[g.q.argmin(), :2].tolist(),
            "first_max_sample_kHz": r.freq_khz[:, 0].max(),
            "second_min_sample_kHz": r.freq_khz[:, 1].min(),
            "third_min_native_kHz": r.spectrum.freq_khz[:, 2].min(),
            "roots_at_80": [a["rho_tor"] for a in rows if a["f_kHz"] == 80 and a["model"] == name],
        }
        data[name + "_kHz"] = r.freq_khz
    write_table(OUT / "sensitivity.csv", rows)
    np.savez_compressed(OUT / "low_branches.npz", **data)
    refined = LowBranches(
        solve(from_bout(GRID, mxg=2, ntheta=512), 6, model="bout", pad=18), max_pitch_step=0.0125
    )
    roots2 = [float(refined.radius(x)) for x, j in refined.crossings(TARGET)]
    checks["refinement_pad18_ntheta512_pitch_step_0.0125"] = {
        "max_delta_rho": float(np.max(abs(roots - np.array(roots2)))),
        "max_delta_first_two_native_kHz": float(
            np.max(abs(refined.spectrum.freq_khz[:, :2] - s.freq_khz[:, :2]))
        ),
    }
    print(json.dumps(checks, indent=2))
    (OUT / "checks.json").write_text(
        json.dumps(checks, indent=2, allow_nan=False) + "\n", encoding="utf8"
    )
    plot_check(scan, rho, amp, roots, peak, half)


if __name__ == "__main__":
    main()
