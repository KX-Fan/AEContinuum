"""Compare the n=4 continuum with reference frequencies on the same flux surfaces."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.io import loadmat

from aecontinuum import from_gfile, solve
from aecontinuum.__main__ import DEMO, PROFILE


def compare(path, reference, out=None):
    if Path(reference).suffix == ".mat":
        ref = loadmat(reference, squeeze_me=True)
    else:
        with np.load(reference) as archive:
            ref = dict(archive)
    g = from_gfile(path, surfaces=ref["psi"])
    stats = dict(
        input=str(path),
        nr=len(g.q),
        reference=str(reference),
        max_abs_dq=float(np.max(abs(g.q - abs(ref["q"])))),
    )
    detail = []
    for model in ("ssw", "full"):
        r = solve(g, 4, model=model, profile=PROFILE, m_range=(9, 25))
        target = np.sort(ref[model], axis=1)
        mask = np.isfinite(target) & (target < 180.0)
        err = abs(r.freq_khz - target)
        stats[model] = {
            "count": int(mask.sum()),
            "median_kHz": float(np.median(err[mask])),
            "p95_kHz": float(np.percentile(err[mask], 95)),
            "max_kHz": float(np.max(err[mask])),
        }
        for i, j in zip(*np.where(mask)):
            detail.append(
                [
                    model,
                    g.psi_n[i],
                    g.rho_tor[i],
                    g.q[i],
                    abs(ref["q"][i]),
                    j + 1,
                    target[i, j],
                    r.freq_khz[i, j],
                    err[i, j],
                ]
            )
    print(json.dumps(stats, indent=2, ensure_ascii=False))
    if out:
        out = Path(out)
        out.mkdir(exist_ok=True, parents=True)
        (out / "comparison.json").write_text(json.dumps(stats, indent=2, ensure_ascii=False) + "\n")
        with (out / "comparison.csv").open("w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(
                [
                    "model",
                    "psi_n",
                    "rho_tor",
                    "q",
                    "q_mas",
                    "rank",
                    "mas_kHz",
                    "calculated_kHz",
                    "abs_error_kHz",
                ]
            )
            writer.writerows(detail)
    return stats


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path, nargs="?", default=DEMO)
    parser.add_argument("--reference", type=Path, default=Path(__file__).with_name("mas_n4.npz"))
    parser.add_argument("-o", "--out", type=Path)
    args = parser.parse_args()
    compare(args.file, args.reference, args.out)
