"""Write a synthetic circular grid for the AEContinuum NetCDF reader."""
from pathlib import Path

import numpy as np
from scipy.io import netcdf_file


def write_grid(path):
    # Concentric circles with psi = r^2 / 2 (SI, coefficient 1 T),
    # constant F = R B_t and B_p = (d psi / d r) / R.
    # This is a geometry test, not a force-balanced experimental equilibrium.
    R0, a, F = 2.0, 0.7, 4.6
    psi_n = np.linspace(0.02, 0.98, 161)
    theta = 2 * np.pi * np.arange(64) / 64
    r = a * np.sqrt(psi_n)
    R = R0 + r[:, None] * np.cos(theta)
    q = F / np.sqrt(R0**2 - r**2)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with netcdf_file(path, "w") as file:
        file.createDimension("x", len(r))
        file.createDimension("y", len(theta))
        for key, data in {
            "Rxy": R,
            "Zxy": r[:, None] * np.sin(theta),
            "Btxy": F / R,
            "Bpxy": r[:, None] / R,
        }.items():
            file.createVariable(key, "d", ("x", "y"))[:] = data
        file.createVariable("psi_axis", "d", ())[...] = 0.0
        file.createVariable("psi_bndry", "d", ())[...] = 0.5 * a**2
        file.createVariable("psixy", "d", ("x",))[:] = 0.5 * r**2
        file.createVariable("ShiftAngle", "d", ("x",))[:] = 2 * np.pi * q
        ni = file.createVariable("Niexp", "d", ("x",))
        ni.units = "m^-3"
        ni[:] = 3e19 * (1 - 0.4 * psi_n)


if __name__ == "__main__":
    destination = Path("results/circular.grid.nc")
    if destination.exists():
        raise SystemExit(f"{destination} already exists. Move it before regenerating.")
    write_grid(destination)
    print(destination)
