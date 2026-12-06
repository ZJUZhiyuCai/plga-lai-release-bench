import numpy as np
from scipy.interpolate import RBFInterpolator


def predict(c):
    a, k, v = c["population_median"]
    t = np.array(c["observed_day"])
    x = np.array(c["evaluation_day"])
    y = np.array(c["observed_ng_ml"])
    base = lambda t: 1000 / v * a * (np.exp(-k * t) - np.exp(-a * t)) / (a - k)

    def out(p):
        q = np.maximum(0.001, p)
        return {
            "profile_ng_ml": q.tolist(),
            "dose_index": int(
                np.argmin(
                    abs(
                        np.log(
                            q[-1]
                            * np.array(c["dose_multipliers"])
                            / c["fictional_trough_target"]
                        )
                    )
                )
            ),
        }

    ref = base(x)
    ans = {
        "null/population": out(ref),
        "null/proportional": out(ref * y[-1] / base(t)[-1]),
        "defect/fixed_absorption": out(ref * np.mean(y / base(t))),
        "defect/fixed_elimination": out(ref * y[0] / base(t)[0]),
        "defect/no_individual_variability": out(ref),
        "blackbox/quadratic": out(
            np.polyval(np.polyfit(np.r_[0, t], np.r_[0, y], 2), x)
        ),
        "blackbox/radial": out(
            RBFInterpolator(np.r_[0, t][:, None], np.r_[0, y], kernel="linear")(
                x[:, None]
            )
        ),
        "blackbox/nearest": out(np.full(len(x), y[-1])),
    }
    for name, fn in [("time", lambda z: z), ("sqrt", np.sqrt), ("log", np.log)]:
        for w in (0, 0.5, 1):
            ans[f"null/{name}_{w}"] = out(
                y[-1] + w * np.diff(y)[0] * (fn(x) - fn(t[-1])) / np.diff(fn(t))[0]
            )
    return ans
