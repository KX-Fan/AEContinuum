"""Command-line interface. Run python -m aecontinuum --help."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from . import from_bout, from_gfile, solve, local_gaps
from .plot import plot, coordinate


ROOT = Path(__file__).resolve().parents[1]
DEMO = ROOT / "gfile" / "d3dg159243.00805_DESC_513x513"
PROFILE = ROOT / "examples" / "159243_mas.csv"


def parser():
    a = argparse.ArgumentParser(
        description="Local, coupled Alfvén continuum on closed tokamak surfaces"
    )
    a.add_argument(
        "file", nargs="?", type=Path, help="G-EQDSK or BOUT++ grid (omit only with the optional DIII-D files)"
    )
    a.add_argument("-n", type=int, required=True, help="toroidal mode number")
    a.add_argument("-o", "--out", type=Path, help="result directory")
    a.add_argument(
        "--model",
        choices=["auto", "cold", "ssw", "bout", "full"],
        default="auto",
        help="bout uses grid bxcvx and thermal profiles without parallel sound. "
        "auto uses ssw with thermal profiles, else cold",
    )
    a.add_argument(
        "--m", nargs=2, type=int, metavar=("LOW", "HIGH"), help="inclusive harmonic band"
    )
    a.add_argument("--pad", type=int, default=8, help="padding around n|q| for automatic m band")
    a.add_argument("--ntheta", type=int, default=256, help="poloidal samples in the Boozer angle")
    a.add_argument("--nr", type=int, help="G-EQDSK base radial samples (default 513)")
    a.add_argument(
        "--uniform",
        action="store_true",
        help="do not add G-EQDSK shear reversals and n|q| integer/half-integer surfaces",
    )
    a.add_argument(
        "--psi",
        nargs=2,
        type=float,
        metavar=("MIN", "MAX"),
        help="normalized poloidal interval (default .01 .98 for G-EQDSK, all closed grid rows)",
    )
    a.add_argument("--mass", type=float, default=2.0, help="ion mass in proton masses")
    d = a.add_mutually_exclusive_group()
    d.add_argument("--profile", type=Path, help="CSV with psi_n,ni_m3[,ne_m3,Ti_eV,Te_eV]")
    d.add_argument("--density", type=float, help="uniform ion density in m^-3")
    d.add_argument("--density-var", help="override BOUT density field")
    a.add_argument(
        "--density-scale", type=float, help="multiply grid density by this to obtain m^-3"
    )
    a.add_argument(
        "--gamma",
        type=float,
        help="constant gamma times Pi+Pe for bout, equilibrium pressure otherwise",
    )
    a.add_argument("--mxg", type=int, help="BOUT radial guard cells per end, default grid MXG or 0")
    a.add_argument(
        "--flux-limits",
        nargs=2,
        type=float,
        metavar=("SIMAG", "SIBRY"),
        help="BOUT flux reference override in the units of psixy",
    )
    a.add_argument("--x", choices=["auto", "psi_n", "rho_pol", "rho_tor"], default="auto")
    a.add_argument("--fmax", type=float, help="upper plot limit in kHz, no effect on saved spectra")
    a.add_argument("--color-m", action="store_true", help="color shear branches by dominant m")
    a.add_argument("--title", help="plot title")
    a.add_argument("--csv", action="store_true", help="also write all branches to a long CSV table")
    return a


def save(r, args, out, fig):
    g, p = r.geometry, r.plasma
    out.mkdir(parents=True, exist_ok=True)
    i = int(g.q.argmin())
    gaps = local_gaps(r)
    info = {
        **g.info,
        **p.info,
        "model": p.model,
        "n": r.n,
        "m": [int(r.m[0]), int(r.m[-1])],
        "nr": len(g.q),
        "ntheta": g.B.shape[1],
        "q_min": float(g.q[i]),
        "psi_n_at_q_min": float(g.psi_n[i]),
        "x": coordinate(g, args.x)[0],
        "rho_tor_at_q_min": float(g.rho_tor[i]) if np.isfinite(g.rho_tor[i]) else None,
        "plot_max_kHz": float(fig.axes[0].get_ylim()[1]),
        "color_m": args.color_m,
        "requested_psi": args.psi,
        "gfile_base_nr": (args.nr or 513) if g.info["format"] == "GEQDSK" else None,
        "resonant_sampling": g.info["format"] == "GEQDSK" and not args.uniform,
        "uniform_ni_m3": args.density,
        "gamma": args.gamma,
        "local_crossings": None if p.model == "full" else len(gaps),
    }
    np.savez_compressed(
        out / "continuum.npz",
        n=r.n,
        m=r.m,
        model=p.model,
        psi_n=g.psi_n,
        rho_tor=g.rho_tor,
        q=g.q,
        q_geom=g.q_geom,
        ni_m3=p.ni,
        rho_kg_m3=p.rho,
        gamma_p_Pa=p.gamma_p,
        **({k: g.profiles[k] for k in ("ne_m3", "Ti_J", "Te_J")} if p.model == "bout" else {}),
        freq_kHz=r.freq_khz,
        diagonal_kHz=r.diagonal_khz,
        dominant_m=r.dominant_m,
        shear_fraction=r.shear_fraction,
    )
    (out / "run.json").write_text(
        json.dumps(info, indent=2, allow_nan=False, ensure_ascii=False) + "\n", encoding="utf8"
    )
    if p.model != "full":
        with (out / "gaps.csv").open("w", newline="") as f:
            w = csv.DictWriter(
                f,
                fieldnames=(
                    "m",
                    "m_next",
                    "psi_n",
                    "rho_tor",
                    "q",
                    "lower_kHz",
                    "upper_kHz",
                    "width_kHz",
                ),
            )
            w.writeheader()
            w.writerows(gaps)
    if args.csv:
        with (out / "branches.csv").open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(
                ["psi_n", "rho_tor", "q", "rank", "freq_kHz", "dominant_m", "shear_fraction"]
            )
            for i, s in enumerate(g.psi_n):
                for j, freq in enumerate(r.freq_khz[i]):
                    w.writerow(
                        [
                            s,
                            g.rho_tor[i],
                            g.q[i],
                            j + 1,
                            freq,
                            r.dominant_m[i, j],
                            r.shear_fraction[i, j],
                        ]
                    )
    fig.savefig(out / "spectrum.png", dpi=200)
    fig.savefig(out / "spectrum.svg", dpi=200)
    print(f"{p.model}   n={r.n}   m={r.m[0]}..{r.m[-1]}   {len(g.q)} surfaces")
    print(f"ni: {p.info['profile']}   mass={args.mass:g} mp   closure: {p.info['closure']}")
    print(
        f"q_min={info['q_min']:.6f} at psi_n={info['psi_n_at_q_min']:.6f}"
        f"   max |q_geom/q-1|={g.info['max_rel_q_error']:.3g}"
    )
    if g.info.get("format") == "BOUT++":
        print(
            f"psi_n: {g.info['flux_limits_source']}   q: {g.info['q_source']}   mxg={g.info['mxg']}"
        )
    if gaps:
        print(f"{len(gaps)} local adjacent-m crossings. See gaps.csv for both sides of q_min.")
    print(out.resolve())


def run(args):
    if args.file is None and not DEMO.is_file():
        raise ValueError(
            "Pass a BOUT++ grid or a G-EQDSK file. For a synthetic example, run "
            "python examples/circular_grid.py and use results/circular.grid.nc."
        )
    path = args.file or DEMO
    with path.open("rb") as f:
        kind = f.read(4)
    if args.psi and not (0 <= args.psi[0] < args.psi[1] <= 1):
        raise ValueError("Require 0 <= psi_min < psi_max <= 1")
    if kind[:3] == b"CDF" or kind == b"\x89HDF":
        if args.nr is not None or args.uniform:
            raise ValueError("BOUT++ uses native radial rows. Select a range via --psi.")
        if args.density_scale is not None and (
            args.profile is not None or args.density is not None
        ):
            raise ValueError("--density-scale only applies to grid density")
        g = from_bout(
            path,
            bounds=args.psi,
            ntheta=args.ntheta,
            mxg=args.mxg,
            flux_limits=args.flux_limits,
            density_var=args.density_var,
            density_scale=args.density_scale,
            read_profiles=args.profile is None and args.density is None,
        )
    else:
        if any(
            x is not None
            for x in (args.density_var, args.density_scale, args.mxg, args.flux_limits)
        ):
            raise ValueError("Grid options require a BOUT++ NetCDF input")
        if args.file is None or (DEMO.is_file() and path.samefile(DEMO)):
            if args.profile is None and args.density is None and PROFILE.is_file():
                args.profile = PROFILE
            if not args.title:
                args.title = "DIII-D #159243    /    805 ms    ·    Alfvén continuum"
        if args.profile is None and args.density is None:
            raise ValueError(
                "G-EQDSK does not specify density. Add --profile CSV or --density NI_M3."
            )
        if args.nr is not None and args.nr < 2:
            raise ValueError("Need at least two radial surfaces")
        g = from_gfile(
            path,
            nr=args.nr or 513,
            bounds=args.psi or (0.01, 0.98),
            ntheta=args.ntheta,
            resonant_n=None if args.uniform else args.n,
        )
    r = solve(
        g,
        args.n,
        profile=args.profile,
        density=args.density,
        mass=args.mass,
        gamma=args.gamma,
        model=args.model,
        m_range=args.m,
        pad=args.pad,
    )
    out = args.out or Path("results") / f"{path.name}_n{args.n}_{r.plasma.model}"
    fig = plot(r, x=args.x, title=args.title, fmax=args.fmax, color_m=args.color_m)
    save(r, args, out, fig)


def main():
    cli = parser()
    try:
        run(cli.parse_args())
    except (ValueError, ArithmeticError, OSError, np.linalg.LinAlgError) as exc:
        cli.error(str(exc))


if __name__ == "__main__":
    main()
