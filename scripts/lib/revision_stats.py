"""Held-out versions of the model in 11_final_analysis.py.

Leave-one-cluster-out, where a cluster is a whole trajectory (cohort, sample) or
a whole cohort. For each held-out cluster:

1. group means of the outcome (1 - AP), disagreement and controls are computed
   on the training rows only, within the cohort-by-signal-by-width groups;
2. training and held-out rows are centred with those training means;
3. common slopes (with intercept) are fitted on the centred training rows,
   once for the controls only (baseline) and once for controls + disagreement
   (augmented);
4. the held-out centred outcome is predicted with both fits.

Held-out residuals from all folds are pooled. R^2 is measured against the
training group mean (a prediction of 0 after centring), i.e. the share of the
within-group variation of an unseen cluster that each model explains.
delta_r2 = R^2(augmented) - R^2(baseline) and delta_rmse = RMSE(augmented) -
RMSE(baseline); a negative delta_rmse means disagreement lowered the error.

Groups include the cohort, so leave-one-cohort-out uses group means pooled over
the training cohorts at the same signal and width.
"""
import numpy as np


def control_names(model):
    return [f"{model}_conf", f"{model}_resampling"] + (["zoops_fraction"] if model == "zoops" else [])


def _fit(x, y):
    design = np.column_stack([np.ones(len(y)), x])
    return np.linalg.lstsq(design, y, rcond=None)[0]


def _predict(coefficients, x):
    return np.column_stack([np.ones(len(x)), x]) @ coefficients


def _matrix(rows, names):
    return np.asarray([[float(r[n]) for n in names] for r in rows], float)


def centre_within(values, groups):
    """Subtract the mean of each group."""
    out = np.asarray(values, float).copy()
    for g in set(groups):
        idx = [i for i, k in enumerate(groups) if k == g]
        out[idx] -= out[idx].mean()
    return out


def _centre(train, test, columns, key):
    """Centre both sets with group means estimated on the training rows only."""
    train_values = _matrix(train, columns)
    test_values = _matrix(test, columns)
    train_keys = [key(r) for r in train]
    test_keys = [key(r) for r in test]
    means = {}
    for group in set(train_keys):
        idx = [i for i, k in enumerate(train_keys) if k == group]
        means[group] = train_values[idx].mean(axis=0)
    missing = set(test_keys) - set(means)
    if missing:
        raise ValueError(f"held-out groups absent from training: {sorted(missing)[:3]}")
    train_centred = train_values - np.vstack([means[k] for k in train_keys])
    test_centred = test_values - np.vstack([means[k] for k in test_keys])
    return train_centred, test_centred


def leave_one_cluster_out(rows, model, cluster, metric="jsd", group=None, controls=None):
    """Pooled held-out R^2 and RMSE of the baseline and augmented models."""
    rows = [dict(r, **{f"{model}_loss": 1 - float(r[f"{model}_ap"])}) for r in rows]
    group = group or (lambda r: (r["cohort"], float(r["signal"]), int(r["width"])))
    controls = control_names(model) if controls is None else list(controls)
    columns = [f"{model}_loss"] + controls + [metric]
    clusters = sorted({cluster(r) for r in rows})
    if len(clusters) < 2:
        raise ValueError("at least two clusters are required")
    observed, base_pred, full_pred, folds = [], [], [], []
    for held in clusters:
        train = [r for r in rows if cluster(r) != held]
        test = [r for r in rows if cluster(r) == held]
        tr, te = _centre(train, test, columns, group)
        y_tr, x_tr, d_tr = tr[:, 0], tr[:, 1:-1], tr[:, -1:]
        y_te, x_te, d_te = te[:, 0], te[:, 1:-1], te[:, -1:]
        if x_tr.shape[1] == 0:  # no controls: the baseline is the training group mean (0 after centring)
            b = np.zeros(len(y_te))
        else:
            b = _predict(_fit(x_tr, y_tr), x_te)
        f = _predict(_fit(np.hstack([x_tr, d_tr]), y_tr), np.hstack([x_te, d_te]))
        observed.append(y_te)
        base_pred.append(b)
        full_pred.append(f)
        folds.append({"held_out": list(held) if isinstance(held, tuple) else held,
                      "n": len(test),
                      "delta_rmse": float(np.sqrt(np.mean((y_te - f) ** 2)) - np.sqrt(np.mean((y_te - b) ** 2)))})
    y = np.concatenate(observed)
    b = np.concatenate(base_pred)
    f = np.concatenate(full_pred)
    total = float(np.sum(y ** 2))
    r2_base = 1 - float(np.sum((y - b) ** 2)) / total
    r2_full = 1 - float(np.sum((y - f) ** 2)) / total
    rmse_base = float(np.sqrt(np.mean((y - b) ** 2)))
    rmse_full = float(np.sqrt(np.mean((y - f) ** 2)))
    return {"n": int(len(y)), "clusters": len(clusters),
            "baseline_r2": r2_base, "full_r2": r2_full, "delta_r2": r2_full - r2_base,
            "baseline_rmse": rmse_base, "full_rmse": rmse_full, "delta_rmse": rmse_full - rmse_base,
            "folds_improved": int(sum(fold["delta_rmse"] < 0 for fold in folds)),
            "folds": folds}


def trajectory_cluster(r):
    return (r["cohort"], int(r["sample"]))


def cohort_cluster(r):
    return r["cohort"]


def pooled_signal_group(r):
    """Group key without cohort, for leave-one-cohort-out."""
    return (float(r["signal"]), int(r["width"]))


def centred_partial(rows, model, target, controls):
    """In-sample partial r and delta R^2 for any target and controls (model of 11_final_analysis)."""
    groups = [(r["cohort"], float(r["signal"]), int(r["width"])) for r in rows]
    y = centre_within([1 - float(r[f"{model}_ap"]) for r in rows], groups)
    d = centre_within([float(r[target]) for r in rows], groups)
    if controls:
        x = np.column_stack([centre_within([float(r[c]) for r in rows], groups) for c in controls])
        ry = y - _predict(_fit(x, y), x)
        rd = d - _predict(_fit(x, d), x)
        base_r2 = 1 - float(np.sum(ry ** 2) / np.sum((y - y.mean()) ** 2))
        full = np.column_stack([x, d])
    else:
        ry, rd, base_r2, full = y, d, 0.0, d[:, None]
    full_r2 = 1 - float(np.sum((y - _predict(_fit(full, y), full)) ** 2) / np.sum((y - y.mean()) ** 2))
    partial = float(np.corrcoef(ry, rd)[0, 1]) if ry.std() and rd.std() else None
    return {"n": len(rows), "within_cell_r": float(np.corrcoef(d, y)[0, 1]), "partial_r": partial,
            "baseline_r2": base_r2, "full_r2": full_r2, "delta_r2": full_r2 - base_r2,
            "residual_y": ry, "residual_d": rd}
