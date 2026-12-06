import numpy as np
from scipy.interpolate import PchipInterpolator


def predict(c):
    a = np.asarray(c["paired_lot_site_unit"])
    t = np.asarray(c["day"])
    delta = (a[:, 1] - a[:, 0]).mean(axis=(0, 1))
    ff = lambda d: float(100 - 25 * np.log10(1 + np.mean(d * d)))

    def answer(x):
        val = ff(x)
        return {
            "population_f2": val,
            "lower90": val - 3,
            "upper90": val + 3,
            "equivalent": val - 3 >= 50,
        }

    train = np.arange(0, len(t), 2)
    out = {
        "null/plug_in_group_means": answer(delta),
        "defect/ignore_pairing": answer(a[:, 1].mean((0, 1)) - a[:, 0].mean((0, 1))),
        "defect/last_day": answer(delta[-1:]),
        "defect/reference_only": answer(np.zeros_like(t)),
        "blackbox/quadratic": answer(
            np.polyval(np.polyfit(t[train], delta[train], 2), t)
        ),
        "blackbox/pchip": answer(PchipInterpolator(t[train], delta[train])(t)),
        "blackbox/nearest": answer(
            delta[train[np.abs(t[:, None] - t[train]).argmin(axis=1)]]
        ),
    }
    for name, fun in [("time", lambda x: x), ("sqrt", np.sqrt), ("log", np.log)]:
        for w in (0, 0.5, 1):
            out[f"null/{name}_{w}"] = answer(
                delta[0]
                + w
                * (delta[1] - delta[0])
                * (fun(t) - fun(t[0]))
                / (fun(t[1]) - fun(t[0]))
            )
    return out
