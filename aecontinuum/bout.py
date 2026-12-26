"""BOUT++ axisymmetric core grids, including the BOUT-PIC hybrid profiles."""
from pathlib import Path

import numpy as np
from scipy.io import netcdf_file
from scipy.constants import elementary_charge

from .geometry import _surface, _assemble, _arc_element


def _read(path, names):
    """Read only requested numeric variables. Return fields in (x, y) order."""
    with Path(path).open("rb") as f:
        magic = f.read(4)
    if magic == b"\x89HDF":
        import h5py

        file = h5py.File(path, "r")
        variables = file
    elif magic[:3] == b"CDF":
        file = netcdf_file(path, "r", mmap=False)
        variables = file.variables
    else:
        raise ValueError("Expected NetCDF3 or NetCDF4/HDF5 grid")
    data, attrs = {}, {}
    with file:
        for key in names:
            if key not in variables:
                continue
            v = variables[key]
            a = np.asarray(v[...], dtype=float).squeeze()
            if hasattr(v, "dimensions"):
                ds = [dim for dim, size in zip(v.dimensions, v.shape) if size > 1]
                attr = v._attributes
            else:
                ds = []
                for dim, size in zip(v.dims, v.shape):
                    if size > 1:
                        ds.append(dim[0].name.split("/")[-1] if len(dim) else dim.label)
                attr = dict(v.attrs)
            if a.ndim == 2 and ds == ["y", "x"]:
                a = a.T
            data[key], attrs[key] = a, attr
    return data, attrs


def _units(attr):
    unit = attr.get("units", "")
    if isinstance(unit, bytes):
        unit = unit.decode(errors="replace")
    return str(unit).lower().replace(" ", "").replace("**", "^")


def _flux_limits(data, attrs, override):
    if override is not None:
        return float(override[0]), float(override[1]), "user"
    for name, low, high in [
        ("psi_tor", "efit_simag", "efit_sibry"),
        ("Niexp", "profile_efit_simag", "profile_efit_sibry"),
        ("Neexp", "profile_efit_simag", "profile_efit_sibry"),
    ]:
        attr = attrs.get(name, {})
        if low in attr and high in attr:
            return float(attr[low]), float(attr[high]), name + " EFIT metadata"
    for low, high in [("psi_axis", "psi_bndry"), ("simag", "sibry")]:
        if low in data and high in data:
            return float(data[low]), float(data[high]), low + "/" + high
    raise ValueError("Supply --flux-limits SIMAG SIBRY for the grid's poloidal flux")


def from_bout(
    path,
    *,
    ntheta=256,
    bounds=None,
    mxg=None,
    flux_limits=None,
    density_var=None,
    density_scale=None,
    read_profiles=True,
):
    """Use native closed radial rows. Temperature in J, density in m^-3."""
    keys = set(
        (
            "Rxy Zxy Bpxy Btxy Bxy hthe dy bxcvx psixy psi_axis psi_bndry simag sibry "
            "psi_tor rho_tor ShiftAngle q qpsi ixseps1 ixseps2 jyseps1_1 jyseps2_2 "
            "jyseps2_1 jyseps1_2 MXG mxg pressure Niexp Neexp Tiexp Teexp Ni0"
        ).split()
    )
    if density_var:
        keys.add(density_var)
    v, attrs = _read(path, keys)
    missing = {"Rxy", "Bpxy", "psixy"} - v.keys()
    if missing or ("Btxy" not in v and "Bxy" not in v):
        raise ValueError(f"Need Rxy, Bpxy, psixy and Btxy (or Bxy). Missing {sorted(missing)}")
    if ntheta < 16 or v["Rxy"].ndim != 2:
        raise ValueError("Need 2D Rxy and ntheta >= 16")
    nx, ny = v["Rxy"].shape
    mxg = int(v.get("MXG", v.get("mxg", 0))) if mxg is None else mxg
    ix = min(nx - mxg, int(v.get("ixseps1", nx)), int(v.get("ixseps2", nx)))
    j0 = int(v.get("jyseps1_1", -1)) + 1
    j1 = int(v.get("jyseps2_2", ny - 1)) + 1
    if int(v.get("jyseps2_1", 0)) != int(v.get("jyseps1_2", 0)):
        raise ValueError("Double-null topology requires a pre-extracted, periodic core grid")
    if not (0 <= j0 < j1 <= ny and j1 - j0 >= 8 and 0 <= mxg < ix):
        raise ValueError("No usable closed region. Check guard cells and separatrix indices.")
    rows = np.arange(mxg, ix)
    pol = slice(j0, j1)

    def field(name):
        a = v[name]
        if a.shape == (nx,):
            a = a[:, None]
        elif a.shape == (ny,):
            a = a[None, :]
        return np.broadcast_to(a, (nx, ny))[rows, pol]

    def radial(name):
        values = field(name)
        mean = np.mean(values, axis=1)
        if np.any(np.ptp(values, axis=1) > 1e-4 * np.maximum(abs(mean), 1e-30)):
            raise ValueError(f"{name} varies on a flux surface. Check x/y and units.")
        return mean

    axis, edge, source = _flux_limits(v, attrs, flux_limits)
    if axis == edge:
        raise ValueError("psi_axis and psi_edge must differ")
    psi = (radial("psixy") - axis) / (edge - axis)
    lo, hi = (0.0, 1.0) if bounds is None else bounds
    mask = (psi > 0) & (psi < 1) & (psi >= lo) & (psi <= hi)
    rows = rows[mask]
    psi = psi[mask]
    if len(psi) < 2 or not (np.all(np.diff(psi) > 0) or np.all(np.diff(psi) < 0)):
        raise ValueError("No monotone closed radial interval. Check --psi, --mxg, --flux-limits.")
    if psi[0] > psi[-1]:
        psi, rows = psi[::-1], rows[::-1]
    r, bp = field("Rxy"), abs(field("Bpxy"))
    if "Btxy" in v:
        bt = abs(field("Btxy"))
    else:
        bt = np.sqrt(field("Bxy") ** 2 - bp**2)
    if "hthe" in v and "dy" in v:
        dl = abs(field("hthe") * field("dy"))
        arc = "hthe*dy"
    elif "Zxy" in v:
        dl = np.array([_arc_element(x, z) for x, z in zip(r, field("Zxy"))])
        arc = "Rxy,Zxy"
    else:
        raise ValueError("Need hthe and dy, or Zxy for periodic arc lengths")
    qkey = next((k for k in ("ShiftAngle", "q", "qpsi") if k in v), None)
    pitch = [None] * len(psi) if qkey is None else radial(qkey)
    if qkey and np.any(pitch * pitch[0] <= 0):
        raise ValueError("Zero or changing sign in unwrapped grid pitch")
    if qkey == "ShiftAngle":
        pitch /= 2 * np.pi
    cv = field("bxcvx") if "bxcvx" in v else [None] * len(psi)
    geometry = [
        _surface(x, p, t, ds, ntheta, q, c) for x, p, t, ds, q, c in zip(r, bp, bt, dl, pitch, cv)
    ]
    rho = np.full_like(psi, np.nan)
    rho_source = "unavailable"
    if flux_limits is None and "rho_tor" in v:
        rho = radial("rho_tor")
        rho_source = "rho_tor"
    elif (
        flux_limits is None
        and "psi_tor" in v
        and (
            _units(attrs["psi_tor"]) in ("1", "dimensionless")
            or "normalized_toroidal_flux" in str(attrs["psi_tor"])
        )
    ):
        rho = np.sqrt(radial("psi_tor"))
        rho_source = "sqrt(psi_tor)"
    if rho_source != "unavailable" and (
        not np.all((rho > 0) & (rho <= 1.00001)) or np.any(np.diff(rho) <= 0)
    ):
        raise ValueError("Invalid normalized toroidal flux in core grid")
    profiles = {}
    ni_key = density_var or ("Niexp" if "Niexp" in v else "Ni0")
    if density_var and density_var not in v:
        raise ValueError(f"No variable {density_var} in grid")
    if read_profiles and ni_key in v:
        units = _units(attrs[ni_key])
        scale = density_scale
        if scale is None and (
            units in ("m^-3", "m-3", "1/m^3", "m^{-3}") or (not units and ni_key == "Niexp")
        ):
            scale = 1.0
        if scale is not None:
            profiles["ni_m3"] = radial(ni_key) * scale
    thermal = ("Neexp", "Tiexp", "Teexp")
    if ni_key == "Niexp" and "ni_m3" in profiles and all(k in v for k in thermal):
        if _units(attrs["Neexp"]) not in ("", "m^-3", "m-3", "1/m^3", "m^{-3}"):
            raise ValueError("Expected Neexp in m^-3")
        profiles["ne_m3"] = radial("Neexp")
        for key, name in [("Tiexp", "Ti_J"), ("Teexp", "Te_J")]:
            unit = _units(attrs[key])
            if unit in ("", "j", "pam^3", "pam3", "joule"):
                scale_t = 1.0
            elif unit in ("ev", "kev"):
                scale_t = elementary_charge * (1e3 if unit == "kev" else 1.0)
            else:
                raise ValueError(f"Unknown {key} units {unit!r}")
            profiles[name] = radial(key) * scale_t
    info = {
        "format": "BOUT++",
        "input": str(path),
        "psi_axis": axis,
        "psi_edge": edge,
        "flux_limits_source": source,
        "rho_source": rho_source,
        "q_source": qkey or "pitch integral",
        "arc_element": arc,
        "input_ny_core": j1 - j0,
        "mxg": mxg,
        "density_field": ni_key,
        "density_scale": density_scale,
        "bxcvx_units": _units(attrs.get("bxcvx", {})),
        "first_x": int(rows[0]),
        "last_x": int(rows[-1]),
    }
    return _assemble(
        psi, rho, geometry, radial("pressure") if "pressure" in v else None, info, profiles
    )
