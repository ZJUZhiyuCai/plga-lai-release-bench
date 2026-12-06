import numpy as np
from scipy.interpolate import RBFInterpolator
from scipy.spatial.distance import cdist
from scipy.optimize import nnls


def predict(c):
    trained = c["calibration"]
    test = c["bridges"]
    k = np.mean(c["standard_pulse_ng_ml"], axis=0)
    n = len(k)
    frac = lambda p: np.mean(p["ivr_pct"], axis=0) / 100
    inc = lambda p: np.diff(np.r_[0, frac(p)])
    y = np.array([np.mean(p["plasma_ng_ml"], axis=0) for p in trained])

    def features(p):
        f = frac(p)
        r = inc(p)
        return np.stack([np.arange(n) / (n - 1), f, r, np.r_[0, r[:-1]]], axis=1)

    def complete(curves):
        q = np.asarray(curves).clip(0, 1e5)
        cm = np.mean(c["comparator_ng_ml"], axis=0)

        def area(z):
            return c["step_days"] * (z.sum(axis=-1) - z[..., -1] / 2)

        d = (
            (q.max(1) / cm.max() >= 0.8)
            & (q.max(1) / cm.max() <= 1.25)
            & (area(q) / area(cm) >= 0.8)
            & (area(q) / area(cm) <= 1.25)
        )
        return {
            "profiles_ng_ml": q.tolist(),
            "cmax_ng_ml": q.max(1).tolist(),
            "auc_ng_day_ml": area(q).tolist(),
            "bridge": d.tolist(),
        }

    tx = np.concatenate([features(p) for p in trained])
    xx = np.concatenate([features(p) for p in test])
    sd = tx.std(0)
    xx = (xx - tx.mean(0)) / sd
    tx = (tx - tx.mean(0)) / sd

    def poly(x):
        return np.column_stack(
            [np.ones(len(x)), x]
            + [x[:, i] * x[:, j] for i in range(x.shape[1]) for j in range(i + 1)]
        )

    yflat = y.ravel()
    out = {
        "blackbox/quadratic": complete(
            (poly(xx) @ np.linalg.lstsq(poly(tx), yflat, rcond=None)[0]).reshape(-1, n)
        ),
        "blackbox/nearest": complete(yflat[cdist(xx, tx).argmin(1)].reshape(-1, n)),
        "blackbox/radial": complete(
            RBFInterpolator(tx, yflat, smoothing=0.002, kernel="thin_plate_spline")(
                xx
            ).reshape(-1, n)
        ),
        "null/mean_curve": complete([y.mean(0)] * len(test)),
    }
    # Continue from the two closest observed release-fraction profiles in profile-distance space.
    tr = np.stack([frac(p) for p in trained])
    for name, fn in [("linear", lambda v: v), ("sqrt", np.sqrt), ("log", np.log1p)]:
        for speed in (0.5, 1.0):
            curves = []
            for p in test:
                dist = np.linalg.norm(tr - frac(p), axis=1)
                i, j = np.argsort(dist)[:2]
                curves.append(
                    y[i]
                    + speed
                    * (y[i] - y[j])
                    * fn(dist[i])
                    / max(fn(dist[j]) - fn(dist[i]), 1e-6)
                )
            out[f"null/{name}_{speed}"] = complete(curves)
    out["null/closest_profile"] = complete(
        [y[np.linalg.norm(tr - frac(p), axis=1).argmin()] for p in test]
    )

    def forward(p, ker, delay):
        b = np.convolve(inc(p), ker)[:n]
        return np.array([np.pad(b, (j, 0))[:n] for j in delay]).T

    for lab, ker, delays in [
        ("no_delay", k, [0]),
        ("instant_disposition", np.r_[k[0], np.zeros(n - 1)], list(range(5))),
    ]:
        x = np.concatenate([forward(p, ker, delays) for p in trained])
        fit = nnls(x, yflat)[0]
        out["defect/" + lab] = complete([forward(p, ker, delays) @ fit for p in test])
    models = []
    for j in range(5):
        x = np.concatenate([forward(p, k, [j]) for p in trained])
        fit = nnls(x, yflat)[0]
        models.append((np.linalg.norm(x @ fit - yflat), j, fit))
    _, j, fit = min(models, key=lambda row: row[0])
    out["defect/single_delay"] = complete([forward(p, k, [j]) @ fit for p in test])
    return out
