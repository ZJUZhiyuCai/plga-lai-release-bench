"""Fit raw release responses by forward interval mass balance and bounded nonlinear least squares."""

import numpy as np
from scipy.optimize import least_squares


def solve(c):
    def exposures(row):
        mass0 = 100.0
        time = 0
        accum = []
        for d, w, tr, m, mw, ph in zip(
            *(
                row[k]
                for k in (
                    "day",
                    "water_g_g",
                    "tracer_um2_d",
                    "dry_mass_pct",
                    "mw_kda",
                    "micro_ph",
                )
            )
        ):
            period = d - time
            trflux = (
                period
                * tr
                / row["radius_um"] ** 2
                * w
                / (w + c["probe_calibration"]["water_half_g_g"])
            )
            acid = (
                period
                * (1 - mw / row["initial_mw_kda"])
                / (1 + 10 ** (ph - c["probe_calibration"]["buffer_probe_pKa"]))
            )
            accum.append([trflux, np.log(mass0 / m), acid])
            mass0 = m
            time = d
        return np.array(accum)

    X = [exposures(r) for r in c["training"]]
    obs = np.stack([np.mean(r["release_pct"], axis=0) for r in c["training"]])

    def response(h, b):
        return 100 * (1 - np.cumprod(np.exp(-h @ b)))

    fit = least_squares(
        lambda b: (np.stack([response(h, b) for h in X]) - obs).ravel(),
        [6, 0.8, 0.08],
        bounds=(0, np.inf),
    ).x
    results = np.stack([response(exposures(r), fit) for r in c["interventions"]])
    delta = np.stack([results[a] - results[b] for a, b in c["matched_pairs"]])
    return {
        "release_pct": results.tolist(),
        "difference_pp": delta.tolist(),
        "active": (np.max(delta, axis=1) >= 5).tolist(),
    }
