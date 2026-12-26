"""Re-evaluate the example on common surfaces with larger Fourier bases."""
import json
import numpy as np
from aecontinuum import solve, from_gfile
from aecontinuum.__main__ import DEMO, PROFILE


def check():
    g = from_gfile(DEMO, resonant_n=4)
    baseline = solve(g, 4, profile=PROFILE)
    expanded = solve(g, 4, profile=PROFILE, pad=14)
    refined = solve(from_gfile(DEMO, surfaces=g.psi_n, ntheta=512), 4, profile=PROFILE)
    mask = baseline.freq_khz < 180

    def error(spec):
        diff = abs(spec.freq_khz[:, : baseline.m.size] - baseline.freq_khz)[mask]
        return {"median_kHz": float(np.median(diff)), "max_kHz": float(diff.max())}

    return {
        "n": 4,
        "model": "ssw",
        "nr": len(g.q),
        "points_below_180_kHz": int(mask.sum()),
        "m_padding_8_to_14": error(expanded),
        "ntheta_256_to_512": error(refined),
    }


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
