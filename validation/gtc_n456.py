"""Plot the n=4,5,6 BOUT++ shear continua. Run python -m validation.gtc_n456."""
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.transforms import ScaledTranslation
import numpy as np

from aecontinuum import LowBranches, from_bout, solve

ROOT = Path(__file__).resolve().parents[1]
GRID = ROOT / "grid_file" / "RSAE_d3d159243_x516_y64_psi0.02_0.65_GTC.grid.nc"
OUT = ROOT / "results" / "bout_gtc_n456"
CASES = [(4, 69.98), (5, 73.8), (6, 79.42)]
INK = "#182937"
SPECTRUM = "#0B6090"
SIMULATION = "#C44716"
LIMIT = 200


def draw():
    g = from_bout(GRID, mxg=2, ntheta=256)
    if not np.all(np.diff(g.rho_tor) > 0):
        raise ValueError("The plot requires an increasing toroidal flux radius.")
    fig, axes = plt.subplots(1, 3, sharex=True, sharey=True, figsize=(183 / 25.4, 66 / 25.4))
    fig.subplots_adjust(left=0.075, right=0.986, top=0.877, bottom=0.18, wspace=0.085)
    for ax, label, (n, frequency) in zip(axes, "abc", CASES):
        spectrum = solve(g, n, model="bout", mass=2, pad=12)
        # Include all native surfaces, resolving narrow gaps between them.
        low = LowBranches(spectrum, max_pitch_step=0.0125)
        x = low.radius(low.psi_n)
        np.testing.assert_allclose(
            low.freq_khz[np.isin(low.psi_n, g.psi_n)], spectrum.freq_khz[:, :2]
        )
        if not np.isfinite(low.freq_khz).all():
            raise ValueError("Invalid frequency in the spectrum")
        ax.plot(x, low.freq_khz, color=SPECTRUM, lw=1.08, solid_capstyle="butt")
        for branch in spectrum.freq_khz[:, 2:].T:
            if branch.min() <= LIMIT:
                ax.plot(g.rho_tor, branch, color=SPECTRUM, lw=1.08)
        ref = ax.axhline(frequency, color=SIMULATION, lw=1.0, ls=(0, (4, 2.2)), zorder=3)
        ax.set(
            xlim=(g.rho_tor[0], g.rho_tor[-1]),
            ylim=(0, LIMIT),
            xticks=[0.2, 0.4, 0.6, 0.8],
            yticks=np.arange(0, LIMIT + 1, 40),
        )
        ax.tick_params(which="major", length=3, width=0.65, pad=3, direction="out")
        ax.tick_params(axis="y", left=True)
        ax.set_xlabel(r"$\rho_{\mathrm{tor}}=\sqrt{\Phi_{\mathrm{N}}}$", labelpad=3.0)

        def header(dx, dy=8):
            return ax.transAxes + ScaledTranslation(dx / 72, dy / 72, fig.dpi_scale_trans)

        ax.text(
            0,
            1,
            label,
            transform=header(0),
            fontsize=9,
            fontweight="bold",
            ha="left",
            va="baseline",
        )
        ax.text(0, 1, rf"$n = {n}$", transform=header(13), fontsize=9, ha="left", va="baseline")
        ax.legend(
            [ref],
            [f"{frequency:g} kHz"],
            bbox_to_anchor=(1, 1),
            bbox_transform=header(0, 6),
            loc="lower right",
            borderaxespad=0,
            borderpad=0,
            handlelength=2.4,
            handletextpad=0.5,
            labelcolor=SIMULATION,
            fontsize=8,
            frameon=False,
        )
    axes[0].set_ylabel("Frequency (kHz)", labelpad=4)
    return fig


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    stem = OUT / "continuum_n456"
    with mpl.rc_context(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 7.5,
            "axes.labelsize": 8.5,
            "mathtext.fontset": "dejavusans",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.65,
            "text.color": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "axes.labelcolor": INK,
            "axes.edgecolor": INK,
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
            "path.simplify": False,
            "figure.facecolor": "white",
        }
    ):
        fig = draw()
        fig.canvas.draw()
        try:
            from audit_panel_alignment import require_matplotlib_panel_alignment
        except ModuleNotFoundError:
            # The published plotting script also runs with the project's dependencies alone.
            rects = np.array([a.get_position().bounds for a in fig.axes])
            np.testing.assert_allclose(np.diff(rects[:, 1:], axis=0), 0, atol=1e-10)
            np.testing.assert_allclose(np.diff(rects[:, 0], n=2), 0, atol=1e-10)
        else:
            (OUT / "qa").mkdir(exist_ok=True)
            require_matplotlib_panel_alignment(
                fig, json_out=OUT / "qa" / "alignment.json", require_panel_labels=True, strict=True
            )
        fig.savefig(stem.with_suffix(".pdf"))
        fig.savefig(stem.with_suffix(".svg"))
        fig.savefig(stem.with_suffix(".png"), dpi=450)
        plt.close(fig)


if __name__ == "__main__":
    main()
