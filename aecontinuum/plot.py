"""Diagnostic figures. Never connect mode labels across a change of branch."""
import numpy as np
from matplotlib import colormaps
from matplotlib.cm import ScalarMappable
from matplotlib.collections import LineCollection
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

from .solver import local_gaps

INK, BLUE, ORANGE, GREY = "#182d44", "#09678a", "#cb5526", "#718195"
LABELS = {
    "rho_tor": r"$\rho_{\rm tor}=\sqrt{\Phi_N}$",
    "rho_pol": r"$\rho_{\rm pol}=\sqrt{\psi_N}$",
    "psi_n": r"$\psi_N$",
}
MODELS = {
    "cold": "Cold shear Alfvén",
    "ssw": "Ideal MHD · slow sound approximation",
    "bout": "BOUT++ · geodesic compression, no parallel sound",
    "full": "Ideal MHD · shear Alfvén and sound",
}


def coordinate(g, name):
    if name == "auto":
        name = "rho_tor" if np.isfinite(g.rho_tor).all() else "psi_n"
    if name == "rho_tor" and not np.isfinite(g.rho_tor).all():
        raise ValueError("Grid lacks normalized toroidal flux. Use --x psi_n or rho_pol.")
    x = {"psi_n": g.psi_n, "rho_pol": np.sqrt(g.psi_n), "rho_tor": g.rho_tor}[name]
    return name, x


def _style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    for k in ("bottom", "left"):
        ax.spines[k].set_color("#8596a3")
    ax.tick_params(labelsize=9, colors=INK, length=3.3, pad=5)
    ax.set_axisbelow(True)
    ax.grid(axis="y", lw=0.55, color="#dce5eb")
    ax.xaxis.set_major_locator(MaxNLocator(6, min_n_ticks=3))
    ax.yaxis.set_major_locator(MaxNLocator(6, min_n_ticks=3))


def _gap_zoom(ax, r, gap, x, xlabel):
    g = r.geometry
    lower, upper = gap["lower_kHz"], gap["upper_kHz"]
    center = np.interp(gap["psi_n"], g.psi_n, x)
    m = gap["m"]
    # The first pair of sorted branches is unambiguous in the reduced models.
    # Limit this view before either of the adjacent integer resonances.
    idx = np.argmin(abs(x - center))
    delta = abs(g.q * abs(r.n) - (m + 0.5))
    left = np.where(delta[:idx] >= 0.39)[0]
    right = np.where(delta[idx:] >= 0.39)[0]
    a = left[-1] if left.size else 0
    b = idx + right[0] if right.size else len(x) - 1
    if a >= b:
        a, b = max(0, idx - 1), min(len(x) - 1, idx + 1)
    xlo, xhi = x[a], x[b]
    ht = max(upper - lower, 0.35 * upper)
    ax.set_xlim(xlo, xhi)
    ax.set_ylim(max(0, lower - 0.5 * ht), upper + 0.5 * ht)
    ax.axvline(center, color=ORANGE, alpha=0.38, lw=1)
    for j in (m, m + 1):
        ax.plot(x, r.diagonal_khz[:, j - r.m[0]], ls=(0, (4, 2.5)), lw=1.4, color=GREY)
    ax.plot(x, r.freq_khz[:, :2], color=BLUE, lw=2.2)
    if gap["width_kHz"] > 0:
        ax.annotate(
            "",
            (center, upper),
            (center, lower),
            arrowprops=dict(
                arrowstyle="<->", color=ORANGE, lw=1.8, shrinkA=2.0, shrinkB=2.0, mutation_scale=12
            ),
        )
    ax.scatter([center] * 2, [lower, upper], s=35, c=ORANGE, ec="white", zorder=4)
    ax.set_title(
        f"Local splitting   ·   m = {m}, {m+1}",
        loc="left",
        fontsize=12,
        weight="bold",
        color=INK,
        pad=29,
    )
    ax.text(
        0,
        1.025,
        f"q = {gap['q']:.5g}     {lower:.2f} – {upper:.2f} kHz",
        size=10,
        color=GREY,
        transform=ax.transAxes,
    )
    handles = [
        Line2D([], [], color=BLUE, lw=2, label="Coupled"),
        Line2D([], [], ls="--", color=GREY, lw=1.4, label="Diagonal only"),
    ]
    ax.legend(
        handles=handles,
        frameon=False,
        loc="upper center",
        ncol=2,
        fontsize=8.7,
        handlelength=1.8,
        columnspacing=1.4,
        bbox_to_anchor=(0.5, -0.205),
    )
    ax.set_xlabel(xlabel, fontsize=12, color=INK)
    ax.set_ylabel("Frequency (kHz)", color=INK)
    ax.xaxis.set_major_locator(MaxNLocator(4, min_n_ticks=3))
    return center, xlo, xhi


def _harmonic_colors(fig, r, top, left, width):
    mask = (r.freq_khz <= top) & (r.shear_fraction > 0.01)
    if not mask.any():
        return None
    m = r.dominant_m[mask]
    a, b = int(m.min()), int(m.max())
    levels = b - a + 1
    palette = ListedColormap(colormaps["turbo"](np.linspace(0.045, 0.96, levels)))
    norm = BoundaryNorm(np.arange(a, b + 2) - 0.5, levels, clip=True)
    scale = ScalarMappable(cmap=palette, norm=norm)
    ax = fig.add_axes([left, 0.047, width, 0.018])
    ticks = np.arange(a, b + 1, max(1, int(np.ceil(levels / 18))))
    bar = fig.colorbar(scale, cax=ax, orientation="horizontal", ticks=ticks)
    bar.outline.set_visible(False)
    ax.tick_params(labelsize=8, length=0, pad=3, colors=INK)
    ax.set_title("Dominant poloidal harmonic  m", loc="left", color=INK, fontsize=9, pad=5)
    return scale


def plot(result, *, x="auto", fmax=None, title=None, color_m=False):
    """Return a Matplotlib figure with an optional adjacent-m crossing detail."""
    r, g = result, result.geometry
    name, coord = coordinate(g, x)
    xlabel = LABELS[name]
    if len(coord) < 2:
        raise ValueError("Need at least two surfaces to plot a radial spectrum")
    full = r.plasma.model == "full"
    if fmax is None:
        scale = np.sqrt(np.mean(g.gradpsi2, axis=1) / np.mean(g.gradpsi2 / g.B**4, axis=1)) / g.D
        from scipy.constants import mu_0

        fmax = 1.25 * np.percentile(scale / np.sqrt(mu_0 * r.plasma.rho) / (2e3 * np.pi), 90)
    if not np.isfinite(fmax) or fmax <= 0:
        raise ValueError("fmax must be positive")
    choices = [
        p
        for p in local_gaps(r)
        if 0 < p["width_kHz"] and p["upper_kHz"] < fmax and g.psi_n[1] < p["psi_n"] < g.psi_n[-2]
    ]
    gap = min(choices, key=lambda a: (a["m"], -a["psi_n"])) if choices else None
    extra = 0.13 if color_m else 0.0
    fig = Figure(figsize=(11.6 if gap else 9.0, 6.45 / (1 - extra)), facecolor="white")

    def ypos(y):
        return extra + (1.0 - extra) * y

    margin = 0.09 if gap else 0.11
    width = 0.50 if gap else 0.85
    main = fig.add_axes([margin, ypos(0.35), width, 0.47 * (1 - extra)])
    safety = fig.add_axes([margin, ypos(0.115), width, 0.17 * (1 - extra)], sharex=main)
    scale = _harmonic_colors(fig, r, fmax, margin, width) if color_m else None
    for ax in (main, safety):
        _style(ax)
    main.set_xlim(coord[0], coord[-1])
    main.set_ylim(0, fmax)
    main.tick_params(labelbottom=False)
    main.set_ylabel("Frequency (kHz)", color=INK, fontsize=11)
    fig.text(
        margin, ypos(0.928), title or "Alfvén continuum", fontsize=17, color=INK, weight="bold"
    )
    fig.text(
        margin,
        ypos(0.875),
        f"n = {r.n}     |     {MODELS[r.plasma.model]}     |     " f"m = {r.m[0]} … {r.m[-1]}",
        color=GREY,
        fontsize=10,
    )
    if full:
        # Spectral points avoid joining a shear branch to a nearby acoustic root.
        mask = r.freq_khz <= fmax
        xx = np.broadcast_to(coord[:, None], r.freq_khz.shape)[mask]
        yy, fraction = r.freq_khz[mask], r.shear_fraction[mask]
        main.scatter(xx, yy, s=1.5, linewidths=0, color="#aebcc8", rasterized=True)
        keep = fraction > 0.01
        if keep.any():
            colors = scale.to_rgba(r.dominant_m[mask][keep]) if scale else BLUE
            main.scatter(
                xx[keep],
                yy[keep],
                s=1 + 10 * fraction[keep],
                linewidths=0,
                alpha=np.sqrt(fraction[keep]),
                color=colors,
                rasterized=True,
            )
        main.legend(
            handles=[
                Line2D([], [], marker="o", ls="", ms=5, color=BLUE, label="Shear-weighted"),
                Line2D([], [], marker=".", ls="", color=GREY, label="All roots"),
            ],
            loc="upper right",
            frameon=True,
            framealpha=0.95,
            edgecolor="none",
            fontsize=9,
            ncol=2,
            handlelength=0.8,
        )
    else:
        visible = np.min(r.freq_khz, axis=0) <= fmax
        if scale:
            for column in np.flatnonzero(visible):
                points = np.column_stack([coord, r.freq_khz[:, column]])
                segments = np.stack((points[:-1], points[1:]), axis=1)
                colors = scale.to_rgba(r.dominant_m[:-1, column])
                main.add_collection(
                    LineCollection(segments, colors=colors, lw=2.2, capstyle="round")
                )
        else:
            main.plot(coord, r.freq_khz[:, visible], color=BLUE, lw=1.75)
    i = int(g.q.argmin())
    for ax in (main, safety):
        ax.axvline(coord[i], color=GREY, ls=(0, (3, 3)), lw=1.0, zorder=0)
    safety.plot(coord, g.q, color=INK, lw=1.8)
    safety.set_ylabel(r"$|q|$", fontsize=12, color=INK)
    safety.set_xlabel(xlabel, fontsize=12, color=INK)
    safety.yaxis.set_major_locator(MaxNLocator(3, min_n_ticks=2))
    safety.margins(y=0.16)
    safety.scatter(coord[i], g.q[i], s=33, color=INK, ec="white", zorder=4)
    safety.text(
        0.025,
        0.77,
        rf"$q_{{\min}} = {g.q[i]:.4f}$",
        transform=safety.transAxes,
        fontsize=10,
        color=INK,
        bbox=dict(facecolor="white", alpha=0.87, edgecolor="none", pad=1.0),
    )
    if gap:
        zoom = fig.add_axes([0.69, ypos(0.27), 0.28, 0.55 * (1 - extra)])
        _style(zoom)
        center, xlo, xhi = _gap_zoom(zoom, r, gap, coord, xlabel)
        for ax in (main, safety):
            ax.axvspan(xlo, xhi, color=ORANGE, alpha=0.08, lw=0, zorder=0)
        main.plot(
            [center] * 2,
            [gap["lower_kHz"], gap["upper_kHz"]],
            color=ORANGE,
            lw=1.4,
            marker="o",
            mfc=ORANGE,
            mec="white",
            ms=5,
        )
        safety.scatter(center, gap["q"], s=36, color=ORANGE, ec="white", zorder=4)
        zoom.text(
            0.5,
            -0.354,
            rf"$\Delta f$ = {gap['width_kHz']:.2f} kHz",
            transform=zoom.transAxes,
            fontsize=12,
            color=ORANGE,
            ha="center",
            weight="bold",
        )
    return fig
