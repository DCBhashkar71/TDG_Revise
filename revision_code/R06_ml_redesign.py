"""
R06 - Machine-learning task redesigned so that labels are not a function of the features.

Answers:
  R1-M1 (option a)  (A) leave-one-source-out: train on two evidence sources, predict
                        tri-disease membership defined by the third source
                    (B) predict genes of HELD-OUT GWAS traits from the discovery evidence,
                        compared with a study-bias-only baseline and against negative-control traits
  R1-M1 (option b)  original model kept only as a descriptive re-scoring (text change)
  R2-minor-9        AUC with bootstrap 95% CI, 3 decimals (original held-out model, part C)
  R1-Methods        seeds and hyper-parameters written to R06_model_settings.txt

Feature groups
  evidence : -log10 GWAS p, -log10 PheGenI p, OT globalScore for each disease (missing = 0)
  bias     : log10 gene length, log10(PubMed+1), genome-wide STRING degree,
             GWAS Catalog records for other traits
Each task is run with evidence-only, bias-only and evidence+bias models.
The quantity to report is the gain of evidence+bias over bias-only.

Set FAST=1 in the environment to use a random forest instead of the stacking ensemble.
Outputs: R06_task_A_leave_one_source_out.csv, R06_task_B_heldout_traits.csv,
         R06_original_model_auc_ci.csv, R06_model_settings.txt
"""
import os
import sys

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier, StackingClassifier, HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, average_precision_score
from sklearn.model_selection import StratifiedKFold, cross_val_predict, train_test_split

import rev_config as C
import rev_utils as U

FAST = os.environ.get("FAST", "0") == "1"
N_BOOT = int(os.environ.get("N_BOOT", 2000))


def make_model(y):
    pos_w = (y == 0).sum() / max((y == 1).sum(), 1)
    rf = RandomForestClassifier(n_estimators=300, max_depth=6, class_weight="balanced",
                                random_state=C.SEED, n_jobs=-1)
    if FAST:
        return rf
    learners = [("rf", rf)]
    try:
        from xgboost import XGBClassifier
        learners.append(("xgb", XGBClassifier(n_estimators=300, max_depth=4, learning_rate=0.05,
                                              scale_pos_weight=pos_w, eval_metric="logloss",
                                              random_state=C.SEED, n_jobs=-1)))
    except ImportError:
        learners.append(("hgb", HistGradientBoostingClassifier(max_depth=4, learning_rate=0.05,
                                                               class_weight="balanced", random_state=C.SEED)))
    try:
        from lightgbm import LGBMClassifier
        learners.append(("lgbm", LGBMClassifier(n_estimators=300, max_depth=4, learning_rate=0.05,
                                                class_weight="balanced", random_state=C.SEED, verbosity=-1)))
    except ImportError:
        pass
    return StackingClassifier(estimators=learners,
                              final_estimator=LogisticRegression(max_iter=1000, class_weight="balanced"),
                              cv=StratifiedKFold(5, shuffle=True, random_state=C.SEED),
                              stack_method="predict_proba", n_jobs=-1)


def boot_ci(y, p, fn, rng, n=N_BOOT):
    y, p = np.asarray(y), np.asarray(p)
    vals = []
    for _ in range(n):
        i = rng.integers(0, len(y), len(y))
        if y[i].min() == y[i].max():
            continue
        vals.append(fn(y[i], p[i]))
    return np.percentile(vals, [2.5, 97.5])


def evaluate(X, y, rng):
    cv = StratifiedKFold(5, shuffle=True, random_state=C.SEED)
    p = cross_val_predict(make_model(y), X, y, cv=cv, method="predict_proba", n_jobs=1)[:, 1]
    auc = roc_auc_score(y, p)
    lo, hi = boot_ci(y, p, roc_auc_score, rng)
    ap = average_precision_score(y, p)
    return {"n": len(y), "positives": int(y.sum()), "prevalence": round(y.mean(), 4),
            "AUC": round(auc, 3), "AUC_CI": f"{lo:.3f}-{hi:.3f}", "PR_AUC": round(ap, 3)}, p


def build_features(cov):
    masters = U.load_masters()
    genes = sorted(set(cov.index[cov["in_evidence_universe"]]))
    F = pd.DataFrame(index=genes)
    flags = {}
    for dis, df in masters.items():
        d = df.drop_duplicates("hgnc_symbol").set_index("hgnc_symbol")
        F[f"{dis}_gwas"] = -np.log10(d["gwas_pvalue"].reindex(genes).clip(lower=1e-300))
        F[f"{dis}_phegeni"] = -np.log10(d["phegeni_pvalue"].reindex(genes).clip(lower=1e-300))
        F[f"{dis}_ot"] = d["ot_score"].reindex(genes)
        flags[dis] = U.source_flags(d.reset_index()).set_index("hgnc_symbol").reindex(genes).fillna(False).astype(bool)
    F = F.fillna(0.0)
    B = cov.loc[genes, U.MATCH_COLS].astype(float)
    return F, B, flags


def main():
    rng = np.random.default_rng(C.SEED)
    cov = U.load_covariates()
    F, B, flags = build_features(cov)
    src_cols = {s: [c for c in F.columns if c.endswith("_" + s)] for s in ("gwas", "phegeni", "ot")}

    # ---------------- Task A: leave one source out ---------------------------
    print("[R06] Task A - leave-one-source-out")
    rows = []
    for label_src in ("ot", "gwas", "phegeni"):
        y = np.all([flags[d][label_src].to_numpy() for d in ("hyp", "obesity", "t2d")], axis=0).astype(int)
        if y.sum() < 20:
            print(f"  label from {label_src}: only {y.sum()} positives - skipped")
            continue
        feat = [c for s, cols in src_cols.items() if s != label_src for c in cols]
        for name, X in (("evidence (other 2 sources)", F[feat]), ("bias only", B),
                        ("evidence + bias", pd.concat([F[feat], B], axis=1))):
            r, _ = evaluate(X.to_numpy(), y, rng)
            r.update({"label_source": label_src, "features": name})
            rows.append(r)
            print(f"  label={label_src:8s} {name:28s} AUC {r['AUC']} [{r['AUC_CI']}]  PR-AUC {r['PR_AUC']} (prev {r['prevalence']})")
    U.save(pd.DataFrame(rows), "R06_task_A_leave_one_source_out.csv")

    # ---------------- Task B: held-out traits --------------------------------
    print("\n[R06] Task B - predict genes of held-out GWAS traits")
    lookup = U.load_symbol_lookup()
    gwas = U.load_gwas()
    rows = []
    for trait, cfg in C.HELDOUT_TRAITS.items():
        tg, _ = U.gwas_trait_gene_set(gwas, cfg["include"], cfg["exclude"], lookup)
        y = F.index.isin(tg).astype(int)
        if y.sum() < 20:
            print(f"  {trait}: {y.sum()} positives - skipped")
            continue
        res = {}
        for name, X in (("evidence", F), ("bias only", B), ("evidence + bias", pd.concat([F, B], axis=1))):
            r, p = evaluate(X.to_numpy(), y, rng)
            res[name] = p
            r.update({"trait": trait, "role": cfg["role"], "features": name})
            rows.append(r)
            print(f"  {trait:26s} {name:16s} AUC {r['AUC']} [{r['AUC_CI']}]  PR-AUC {r['PR_AUC']} (prev {r['prevalence']})")
        # paired bootstrap of the AUC gain from adding evidence to the bias-only model
        d = []
        for _ in range(N_BOOT):
            i = rng.integers(0, len(y), len(y))
            if y[i].min() == y[i].max():
                continue
            d.append(roc_auc_score(y[i], res["evidence + bias"][i]) - roc_auc_score(y[i], res["bias only"][i]))
        rows.append({"trait": trait, "role": cfg["role"], "features": "GAIN: (evidence+bias) - bias",
                     "AUC": round(roc_auc_score(y, res["evidence + bias"]) - roc_auc_score(y, res["bias only"]), 3),
                     "AUC_CI": f"{np.percentile(d, 2.5):.3f}-{np.percentile(d, 97.5):.3f}"})
    U.save(pd.DataFrame(rows), "R06_task_B_heldout_traits.csv")

    # ---------------- Part C: original model, AUC with CI --------------------
    print("\n[R06] Part C - original v4 model with bootstrap CI")
    try:
        import joblib
        fv4 = pd.read_csv(C.FEATURES_V4)
        model = joblib.load(C.MODEL_V4)
        X = fv4.drop(columns=["hgnc_symbol", "label"])
        y = fv4["label"]
        _, Xte, _, yte = train_test_split(X, y, test_size=0.20, stratify=y, random_state=42)
        p = model.predict_proba(Xte)[:, 1]
        lo, hi = boot_ci(yte, p, roc_auc_score, rng)
        alo, ahi = boot_ci(yte, p, average_precision_score, rng)
        out = pd.DataFrame([{"test_n": len(yte), "test_positives": int(yte.sum()),
                             "AUC": round(roc_auc_score(yte, p), 3), "AUC_95CI": f"{lo:.3f}-{hi:.3f}",
                             "PR_AUC": round(average_precision_score(yte, p), 3), "PR_AUC_95CI": f"{alo:.3f}-{ahi:.3f}"}])
        U.save(out, "R06_original_model_auc_ci.csv")
        print(out.to_string(index=False))
    except Exception as e:  # noqa
        print("  skipped (needs ml_feature_matrix_v4.csv and stacking_model_v4.pkl):", e)

    with open(os.path.join(C.REV, "R06_model_settings.txt"), "w") as fh:
        fh.write(f"seed={C.SEED}; 5-fold stratified CV (shuffle, random_state={C.SEED}); out-of-fold predictions;\n"
                 f"model={'RandomForest(300, depth 6, balanced)' if FAST else 'Stacking[RF(300,d6,balanced), XGB(300,d4,lr0.05,scale_pos_weight), LGBM(300,d4,lr0.05,balanced)] -> LogisticRegression(balanced)'};\n"
                 f"hyper-parameters fixed a priori (no search); bootstrap CIs with {N_BOOT} resamples.\n")


if __name__ == "__main__":
    sys.exit(main())
