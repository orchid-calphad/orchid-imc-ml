"""Train the H and S models on the ORCHID cohort; evaluate in sample,
grouped by binary system (GroupKFold, 5 folds, 3 seeds), on the released
fold_lso assignment, and with record-level random 5-fold splits for contrast.
Writes metrics.json and oof_predictions.csv.
"""
import json
import sys
import warnings

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor, RandomForestRegressor
from sklearn.linear_model import LinearRegression, RidgeCV
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.model_selection import GroupKFold, KFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from features import featurize  # noqa: E402

warnings.filterwarnings("ignore")
SEEDS = [0, 1, 2]


def model_H(seed):
    return HistGradientBoostingRegressor(max_iter=300, learning_rate=0.05, max_leaf_nodes=31,
                                         min_samples_leaf=20, l2_regularization=1.0,
                                         early_stopping=False, random_state=seed)


def model_S(seed):
    return RandomForestRegressor(n_estimators=300, min_samples_leaf=5, max_features=1.0,
                                 n_jobs=-1, random_state=seed)


def ridge(seed):
    return make_pipeline(StandardScaler(), RidgeCV(alphas=np.logspace(-3, 3, 13)))


def metrics(y, p):
    return dict(n=int(len(y)), R2=float(r2_score(y, p)),
                RMSE=float(np.sqrt(mean_squared_error(y, p))), MAE=float(mean_absolute_error(y, p)))


def oof(make, X, y, splits):
    pred = np.full(len(y), np.nan)
    for tr, te in splits:
        m = make()
        m.fit(X.iloc[tr], y[tr])
        pred[te] = m.predict(X.iloc[te])
    assert not np.isnan(pred).any()
    return pred


def summarise(runs):
    keys = runs[0].keys()
    out = {}
    for k in keys:
        if k == "n":
            out[k] = runs[0][k]
            continue
        vals = np.array([r[k] for r in runs])
        out[k] = dict(mean=float(vals.mean()), sd=float(vals.std(ddof=1)) if len(vals) > 1 else 0.0)
    return out


def evaluate(df, X, y, make, label, extra_cols=None):
    groups = df.system_id.values
    res = {}
    full = make(0)
    full.fit(X, y)
    res["in_sample"] = metrics(y, full.predict(X))
    in_sample_pred = full.predict(X)
    g_runs, g_re, g_nonre, r_runs = [], [], [], []
    oof_seed0 = None
    re = df.flag_rare_earth.values.astype(bool)
    for seed in SEEDS:
        gkf = GroupKFold(n_splits=5, shuffle=True, random_state=seed)
        p = oof(lambda: make(seed), X, y, list(gkf.split(X, y, groups)))
        g_runs.append(metrics(y, p))
        g_re.append(metrics(y[re], p[re]))
        g_nonre.append(metrics(y[~re], p[~re]))
        if seed == 0:
            oof_seed0 = p
        kf = KFold(n_splits=5, shuffle=True, random_state=seed)
        pr = oof(lambda: make(seed), X, y, list(kf.split(X)))
        r_runs.append(metrics(y, pr))
    res["grouped_cv"] = summarise(g_runs)
    res["grouped_cv_per_seed"] = g_runs
    res["grouped_cv_rare_earth"] = summarise(g_re)
    res["grouped_cv_no_rare_earth"] = summarise(g_nonre)
    res["random_record_cv"] = summarise(r_runs)
    # released deterministic leave-chemical-system-out folds
    folds = df.fold_lso.values
    splits = [(np.where(folds != k)[0], np.where(folds == k)[0]) for k in range(5)]
    res["released_fold_lso"] = metrics(y, oof(lambda: make(0), X, y, splits))
    print(f"{label}: in-sample R2 {res['in_sample']['R2']:.3f} | grouped CV R2 "
          f"{res['grouped_cv']['R2']['mean']:.3f}±{res['grouped_cv']['R2']['sd']:.3f} RMSE "
          f"{res['grouped_cv']['RMSE']['mean']:.2f} MAE {res['grouped_cv']['MAE']['mean']:.2f} | "
          f"random CV R2 {res['random_record_cv']['R2']['mean']:.3f} | fold_lso R2 "
          f"{res['released_fold_lso']['R2']:.3f}")
    return res, in_sample_pred, oof_seed0


def grouped_only(df, X, y, make):
    runs = []
    for seed in SEEDS:
        gkf = GroupKFold(n_splits=5, shuffle=True, random_state=seed)
        runs.append(metrics(y, oof(lambda: make(seed), X, y, list(gkf.split(X, y, df.system_id.values)))))
    return summarise(runs)


def main():
    cohort = pd.read_csv("cohort.csv", keep_default_na=False, na_values=[""])
    out = {"seeds": SEEDS, "cv": "GroupKFold(5, shuffle=True) by system_id; metrics on pooled out-of-fold predictions"}
    preds = []
    for tag in ("main", "all"):
        out[tag] = {}
        for target, col, make in (("H", "dH_kJ_per_mol_atom", model_H), ("S", "dS_J_per_mol_atom_K", model_S)):
            df = cohort[cohort[f"in_{target}_{tag}"]].reset_index(drop=True)
            X = featurize(df)
            if target == "S":
                X["S_ser_weighted"] = df.S_ser_weighted.values
            y = df[col].values
            res, ins, oo = evaluate(df, X, y, make, f"[{tag}] {target}")
            res["cohort"] = dict(records=len(df), systems=int(df.system_id.nunique()),
                                 assessments=int(df.assessment.nunique()),
                                 rare_earth_share=float(df.flag_rare_earth.mean()), features=int(X.shape[1]))
            if tag == "main":
                base = {}
                if target == "H":
                    base["miedema_linear"] = grouped_only(df, X[["miedema_dH_chem"]], y, lambda s: LinearRegression())
                base["ridge_all_features"] = grouped_only(df, X, y, ridge)
                base["train_mean"] = grouped_only(df, X[["stoich_minority"]].assign(stoich_minority=0.0), y,
                                                  lambda s: LinearRegression())
                res["baselines_grouped_cv"] = base
                for k, v in base.items():
                    print(f"   baseline {k}: R2 {v['R2']['mean']:.3f} RMSE {v['RMSE']['mean']:.2f} MAE {v['MAE']['mean']:.2f}")
                preds.append(df[["system_id", "assessment", "phase_instance", "x", "flag_rare_earth"]].assign(
                    target=target, actual=y, pred_in_sample=ins, pred_grouped_cv_seed0=oo))
            out[tag][target] = res
    pd.concat(preds).to_csv("oof_predictions.csv", index=False)
    with open("metrics.json", "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
