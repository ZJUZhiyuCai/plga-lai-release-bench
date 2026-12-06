"""Estimate competing cumulative exposures from matched sacrificial assays."""

import numpy as np
from scipy.optimize import nnls


def solve(c):
    def features(r):
        d = np.diff(np.r_[0, r["day"]])
        w = np.array(r["water_g_g"])
        pore = (
            np.pi**2
            * np.array(r["tracer_um2_d"])
            * w
            / (c["probe_calibration"]["water_half_g_g"] + w)
            / r["radius_um"] ** 2
        )
        acid = (1 - np.array(r["mw_kda"]) / r["initial_mw_kda"]) / (
            1
            + 10
            ** (np.array(r["micro_ph"]) - c["probe_calibration"]["buffer_probe_pKa"])
        )
        return np.column_stack(
            (
                np.cumsum(d * pore),
                -np.log(np.array(r["dry_mass_pct"]) / 100),
                np.cumsum(d * acid) / 12,
            )
        )

    x = np.concatenate([features(r) for r in c["training"]])
    y = np.concatenate([np.mean(r["release_pct"], axis=0) for r in c["training"]])
    left = np.maximum(1 - y / 100, 0.002)
    beta = nnls(x * left[:, None], -np.log(left) * left)[0]
    curves = np.stack(
        [100 * (-np.expm1(-features(r) @ beta)) for r in c["interventions"]]
    )
    z = np.stack([curves[a] - curves[b] for a, b in c["matched_pairs"]])
    return {
        "release_pct": curves.tolist(),
        "difference_pp": z.tolist(),
        "active": (
            z.max(axis=1) >= c["probe_calibration"]["active_difference_pp"]
        ).tolist(),
    }
