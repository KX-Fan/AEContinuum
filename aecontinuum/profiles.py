"""Density and thermal closure. Input pressure is deliberately opt-in."""
from dataclasses import dataclass

import numpy as np
from scipy.constants import elementary_charge, proton_mass
from scipy.interpolate import PchipInterpolator


@dataclass
class Plasma:
    ni: np.ndarray
    rho: np.ndarray
    gamma_p: np.ndarray
    model: str
    info: dict


def _csv(path, psi):
    table = np.genfromtxt(path, names=True, delimiter=",", encoding="utf-8-sig", ndmin=1)
    names = table.dtype.names
    if not {"psi_n", "ni_m3"}.issubset(names) or len(table) < 2:
        raise ValueError("Profile needs CSV columns psi_n,ni_m3 and at least two rows")
    x = table["psi_n"]
    if np.any(np.diff(x) <= 0) or x[0] > psi.min() or x[-1] < psi.max():
        raise ValueError("Profile psi_n must increase and cover every selected surface")

    def interpolate(name):
        return PchipInterpolator(x, table[name], extrapolate=False)(psi)

    p = {"ni_m3": interpolate("ni_m3")}
    if "gamma_p_Pa" in names:
        p["gamma_p_Pa"] = interpolate("gamma_p_Pa")
    elif "Te_eV" in names or "Ti_eV" in names:
        if not {"ne_m3", "Te_eV", "Ti_eV"}.issubset(names):
            raise ValueError("Include ne_m3,Te_eV,Ti_eV together for the thermal closure")
        p.update(
            ne_m3=interpolate("ne_m3"),
            Ti_J=interpolate("Ti_eV") * elementary_charge,
            Te_J=interpolate("Te_eV") * elementary_charge,
        )
    return p


def plasma(g, *, model="auto", profile=None, density=None, mass=2.0, gamma=None):
    """Return mass density in kg/m^3 and effective compressional pressure in Pa."""
    if density is not None and profile is not None:
        raise ValueError("Select one of density and profile")
    if model == "bout":
        if g.info.get("format") != "BOUT++" or g.bxcvx is None:
            raise ValueError("bout requires a BOUT++ grid with bxcvx in T")
        if (
            g.info.get("bxcvx_units", "") not in ("", "t", "tesla")
            or g.bxcvx.shape != g.B.shape
            or not np.isfinite(g.bxcvx).all()
        ):
            raise ValueError("Expected a finite (b x kappa).grad(psi) in T for every grid point")
        if (
            density is not None
            or profile is not None
            or g.info.get("density_scale") is not None
            or g.info.get("density_field") != "Niexp"
            or not {"ni_m3", "ne_m3", "Ti_J", "Te_J"}.issubset(g.profiles)
        ):
            raise ValueError("bout uses only grid Niexp, Neexp, Tiexp, Teexp without overrides")
    if profile is not None:
        p, source = _csv(profile, g.psi_n), str(profile)
    elif density is not None:
        p = {"ni_m3": np.broadcast_to(np.asarray(density, float), g.q.shape)}
        source = "specified ni_m3"
    else:
        p, source = g.profiles, g.info.get("density_field", "grid")
    if "ni_m3" not in p:
        raise ValueError(
            "Density required for kHz. Supply --profile CSV or --density NI_M3. "
            "For normalized grid fields use --density-var Ni0 --density-scale SCALE."
        )
    ni = p["ni_m3"]
    if not np.all(np.isfinite(ni) & (ni > 0)) or not np.isfinite(mass) or mass <= 0:
        raise ValueError("Ion density and mass must be finite and positive")
    if model not in ("auto", "cold", "ssw", "bout", "full"):
        raise ValueError("Choose auto, cold, ssw, bout or full")
    if gamma is not None and (not np.isfinite(gamma) or gamma <= 0 or model == "cold"):
        raise ValueError("--gamma requires positive gamma and a finite-pressure model")
    closure = "zero pressure"
    pg = None
    if model != "cold":
        if gamma is not None and model != "bout":
            if g.pressure is None:
                raise ValueError("No equilibrium pressure in grid for --gamma")
            pg = gamma * g.pressure
            closure = f"{gamma:g} * equilibrium pressure"
        elif "gamma_p_Pa" in p and model != "bout":
            pg, closure = p["gamma_p_Pa"], "CSV gamma_p_Pa"
        elif all(k in p for k in ("Ti_J", "Te_J", "ne_m3")):
            if np.any((p["Ti_J"] < 0) | (p["Te_J"] < 0) | (p["ne_m3"] <= 0)):
                raise ValueError("Invalid thermal profiles")
            pi, pe = ni * p["Ti_J"], p["ne_m3"] * p["Te_J"]
            if gamma is None:
                pg = 1.75 * pi + pe
                closure = "7/4 Pi + Pe"
            else:
                pg = gamma * (pi + pe)
                closure = f"{gamma:g} * (Pi + Pe)"
    if model == "auto":
        model = "ssw" if pg is not None else "cold"
    if model == "cold":
        pg = np.zeros_like(ni)
    if pg is None:
        raise ValueError(f"{model} needs thermal profiles or explicit --gamma for equilibrium p")
    if not np.all(np.isfinite(pg) & (pg >= 0)) or (model == "full" and np.any(pg == 0)):
        raise ValueError(
            "Invalid effective pressure. Full MHD requires strictly positive pressure."
        )
    info = {"profile": source, "ion_mass_mp": mass, "closure": closure}
    if model == "bout":
        info.update(
            curvature="bxcvx",
            thermal_fields=["Niexp", "Neexp", "Tiexp", "Teexp"],
            parallel_sound=False,
            geodesic_compression=True,
            GK_gamma=gamma is None,
        )
    return Plasma(
        ni,
        ni * mass * proton_mass,
        pg,
        model,
        info,
    )
