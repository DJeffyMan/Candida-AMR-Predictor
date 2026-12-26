#!/usr/bin/env python3
"""
Gate A - the generalization gate.

Can a model that combines three features beat the best single feature at residue
positions it has never seen?

Run from anywhere:
    python gate_a.py                 # expects ../inputs/ next to this script
    python gate_a.py --inputs DIR --outdir DIR

Inputs needed (see download_inputs.sh):
    select_coef_all_conditions_CB_2023-12-07.csv
    CaErg11_GEMME.txt
    foldx_CaERG11.csv
    summary_structure_dist_substrate3.xlsx
"""
import argparse, pathlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import roc_auc_score, average_precision_score, roc_curve, brier_score_loss
from scipy.stats import wilcoxon

FEATS = ["gemme", "ddG", "dist_HEM"]
NICE = {"gemme": "GEMME conservation", "ddG": "FoldX \u0394\u0394G", "dist_HEM": "Distance to heme"}
DRUGS = ["Fluco", "Itra", "Vorico", "Posaco", "Isa", "Clotri"]
DRUG_SHORT = ["Flu", "Itra", "Vori", "Posa", "Isa", "Clo"]
C_COMB, C_GEM, C_DDG, C_DIST = "#B2182B", "#2F2F2F", "#8A8A8A", "#5C5C5C"
N_SEEDS, N_BOOT, N_PERM = 20, 2000, 200


def model():
    return Pipeline([("sc", StandardScaler()),
                     ("lr", LogisticRegression(max_iter=2000))])


def load(indir):
    """Read the four deposit files and return one tidy table per variant."""
    indir = pathlib.Path(indir)

    # GEMME. The .txt keeps its row labels (one-letter amino-acid codes, lower
    # case); columns V1..V528 are protein positions 1..528. The .csv in the same
    # folder loses the labels into a column headed V1, so use the .txt.
    gem = pd.read_csv(indir / "CaErg11_GEMME.txt", sep=r"\s+", quotechar='"')
    gem.index = [i.upper() for i in gem.index]
    gem.columns = [int(c[1:]) for c in gem.columns]
    gem_long = gem.stack(future_stack=True).rename("gemme").reset_index()
    gem_long.columns = ["aa", "position", "gemme"]

    dms = pd.read_csv(indir / "select_coef_all_conditions_CB_2023-12-07.csv", index_col=0)

    foldx = pd.read_csv(indir / "foldx_CaERG11.csv")
    fx = (foldx[foldx.Antifungal.isna()][["position", "aa", "ddG"]]
          .drop_duplicates(subset=["position", "aa"]))

    st = pd.read_excel(indir / "summary_structure_dist_substrate3.xlsx")
    dist = st.pivot_table(index="res_num", columns="molecule",
                          values="min_dist", aggfunc="min")[["HEM"]]
    dist.columns = ["dist_HEM"]
    return dms, gem_long, fx, dist


def check_gemme_alignment(dms, gem_long):
    """GEMME leaves the wild-type cell empty, so the wild-type residue of every
    scanned position should have no GEMME value. That pins the mapping."""
    wt = dms.groupby("position").aa_WT.agg(lambda s: s.mode().iat[0])
    out = {}
    for shift in (0, -1, 1):
        g = gem_long.copy()
        g["position"] = g["position"] + shift
        m = (pd.DataFrame({"position": wt.index, "wt_aa": wt.values})
             .merge(g.rename(columns={"aa": "wt_aa"}), on=["position", "wt_aa"], how="left"))
        out[shift] = float(((m.gemme.abs() < 1e-9) | m.gemme.isna()).mean())
    print("GEMME alignment check - fraction of %d scanned positions whose wild-type "
          "residue has no GEMME value:" % len(wt))
    for s, v in out.items():
        print("    offset %+d : %.3f" % (s, v))
    assert out[0] > 0.99 > max(out[-1], out[1]), "GEMME position mapping does not check out"
    return out


def table_for(dms, gem_long, fx, dist, drug):
    sub = dms[(dms.Antifungal == drug) & (dms.aa != "*")].copy()
    sub = sub[sub.aa != sub.aa_WT]
    sub["resistant"] = ((sub.adjusted_p_value < 0.01) & (sub.select_coef > 0)).astype(int)
    return (sub[["position", "aa", "aa_WT", "select_coef", "adjusted_p_value", "resistant"]]
            .merge(gem_long, on=["position", "aa"], how="left")
            .merge(fx, on=["position", "aa"], how="left")
            .merge(dist, left_on="position", right_index=True, how="left")
            .reset_index(drop=True))


def run_cv(X, y, groups, seed, n_splits=5):
    """One position-held-out cross-validation.

    Returns per-fold metrics and, for every variant, the score it was given by a
    model that never saw its position. Single-feature baselines get their
    direction from the training folds only.
    """
    cv = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    oof = {k: np.full(len(y), np.nan) for k in ["combined"] + FEATS}
    rows = []
    for k, (tr, te) in enumerate(cv.split(X, y, groups)):
        p = model().fit(X[tr], y[tr]).predict_proba(X[te])[:, 1]
        oof["combined"][te] = p
        rec = {"seed": seed, "fold": k + 1, "n_test": len(te),
               "positions_test": len(np.unique(groups[te])),
               "n_resistant_test": int(y[te].sum()),
               "auc_combined": roc_auc_score(y[te], p),
               "ap_combined": average_precision_score(y[te], p)}
        for j, f in enumerate(FEATS):
            sign = 1.0 if roc_auc_score(y[tr], X[tr, j]) >= 0.5 else -1.0
            oof[f][te] = sign * X[te, j]
            rec["auc_" + f] = roc_auc_score(y[te], oof[f][te])
            rec["ap_" + f] = average_precision_score(y[te], oof[f][te])
        rows.append(rec)
    return pd.DataFrame(rows), oof


def bootstrap(y, groups, oof, best, n_boot=N_BOOT, seed=1):
    """Resample positions, not variants: position is the unit that must generalize."""
    rng = np.random.default_rng(seed)
    pos = np.unique(groups)
    idx = {p: np.where(groups == p)[0] for p in pos}
    out = {k: [] for k in ["combined"] + FEATS + ["delta"]}
    for _ in range(n_boot):
        ii = np.concatenate([idx[p] for p in rng.choice(pos, len(pos), replace=True)])
        yy = y[ii]
        if yy.min() == yy.max():
            continue
        a = roc_auc_score(yy, oof["combined"][ii])
        out["combined"].append(a)
        for f in FEATS:
            out[f].append(roc_auc_score(yy, oof[f][ii]))
        out["delta"].append(a - roc_auc_score(yy, oof[best][ii]))
    return {k: np.array(v) for k, v in out.items()}


def permutation_null(X, y, groups, n_perm=N_PERM):
    """Shuffle whole positions' label blocks between equally sized positions and
    re-run the entire cross-validation each time."""
    pos = np.unique(groups)
    idx = {p: np.where(groups == p)[0] for p in pos}
    by_size = {}
    for p in pos:
        by_size.setdefault(len(idx[p]), []).append(p)
    aucs = []
    for s in range(n_perm):
        rng = np.random.default_rng(1000 + s)
        yp = y.copy()
        for ps in by_size.values():
            for tgt, src in zip(ps, rng.permutation(ps)):
                yp[idx[tgt]] = y[idx[src]]
        cv = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=s)
        o = np.full(len(yp), np.nan)
        for tr, te in cv.split(X, yp, groups):
            o[te] = model().fit(X[tr], yp[tr]).predict_proba(X[te])[:, 1]
        aucs.append(roc_auc_score(yp, o))
    return np.array(aucs)


def wilson(k, n, z=1.96):
    ph, den = k / n, 1 + z * z / n
    c = (ph + z * z / (2 * n)) / den
    h = z * np.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / den
    return c - h, c + h


def style():
    plt.rcParams.update({
        "figure.dpi": 120, "savefig.dpi": 400, "savefig.bbox": "tight",
        "font.size": 10, "axes.labelsize": 10, "axes.titlesize": 10,
        "axes.titlelocation": "left", "axes.titleweight": "regular",
        "legend.fontsize": 9, "legend.frameon": False,
        "xtick.labelsize": 8, "ytick.labelsize": 8,
        "xtick.direction": "out", "ytick.direction": "out",
        "axes.spines.top": False, "axes.spines.right": False,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def letter(ax, s, dx=-0.16, dy=1.02):
    ax.text(dx, dy, s, transform=ax.transAxes, fontweight="bold",
            fontsize=11, ha="left", va="bottom")


def main():
    ap = argparse.ArgumentParser()
    here = pathlib.Path(__file__).resolve().parent
    ap.add_argument("--inputs", default=str(here.parent / "inputs"))
    ap.add_argument("--outdir", default=str(here.parent))
    a = ap.parse_args()
    out = pathlib.Path(a.outdir)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    (out / "tables").mkdir(parents=True, exist_ok=True)

    dms, gem_long, fx, dist = load(a.inputs)
    check_gemme_alignment(dms, gem_long)

    df = table_for(dms, gem_long, fx, dist, "Fluco")
    df.to_csv(out / "tables" / "erg11_features_joined.csv", index=False)
    d = df.dropna(subset=FEATS).reset_index(drop=True)
    print("\n%d missense variants, %d with all three features, %d positions, %.1f%% resistant"
          % (len(df), len(d), d.position.nunique(), 100 * d.resistant.mean()))

    y, groups, X = d.resistant.values, d.position.values, d[FEATS].values

    folds, pooled_rows, oof0 = [], [], None
    for s in range(N_SEEDS):
        fdf, oof = run_cv(X, y, groups, s)
        folds.append(fdf)
        if s == 0:
            oof0 = oof
        r = {"seed": s}
        for k in ["combined"] + FEATS:
            r["auc_" + k] = roc_auc_score(y, oof[k])
            r["ap_" + k] = average_precision_score(y, oof[k])
        pooled_rows.append(r)
    folds = pd.concat(folds, ignore_index=True)
    pooled = pd.DataFrame(pooled_rows)
    folds.to_csv(out / "tables" / "gate_a_fold_results.csv", index=False)

    best = max(FEATS, key=lambda f: pooled["auc_" + f].mean())
    B = bootstrap(y, groups, oof0, best)
    null = permutation_null(X, y, groups)
    obs = roc_auc_score(y, oof0["combined"])
    perm_p = (1 + int((null >= obs).sum())) / (len(null) + 1)

    print("\nPooled held-out AUC over %d fold assignments" % N_SEEDS)
    for k in ["combined"] + FEATS:
        v, b = pooled["auc_" + k], B[k]
        print("    %-10s %.3f   95%% CI %.3f-%.3f" %
              (k, v.mean(), np.percentile(b, 2.5), np.percentile(b, 97.5)))
    print("\n  best single feature: %s" % best)
    print("  delta AUC %+.3f   95%% CI %+.3f to %+.3f   one-sided p = %.3f"
          % (B["delta"].mean(), np.percentile(B["delta"], 2.5),
             np.percentile(B["delta"], 97.5), float((B["delta"] <= 0).mean())))
    dlt = folds.auc_combined - folds["auc_" + best]
    print("  combined wins %d of %d folds, Wilcoxon p = %.2e"
          % (int((dlt > 0).sum()), len(dlt), wilcoxon(folds.auc_combined, folds["auc_" + best]).pvalue))
    print("  permutation null: mean %.3f, max %.3f; observed %.3f, p = %.4f"
          % (null.mean(), null.max(), obs, perm_p))

    pd.DataFrame(
        [{"model": "Combined logistic regression", "auc_pooled": round(pooled.auc_combined.mean(), 3),
          "auc_ci_low": round(float(np.percentile(B["combined"], 2.5)), 3),
          "auc_ci_high": round(float(np.percentile(B["combined"], 97.5)), 3),
          "avg_precision": round(pooled.ap_combined.mean(), 3)}] +
        [{"model": "Single feature: " + f, "auc_pooled": round(pooled["auc_" + f].mean(), 3),
          "auc_ci_low": round(float(np.percentile(B[f], 2.5)), 3),
          "auc_ci_high": round(float(np.percentile(B[f], 97.5)), 3),
          "avg_precision": round(pooled["ap_" + f].mean(), 3)} for f in FEATS] +
        [{"model": "Random (prevalence)", "auc_pooled": 0.5, "auc_ci_low": np.nan,
          "auc_ci_high": np.nan, "avg_precision": round(float(y.mean()), 3)}]
    ).to_csv(out / "tables" / "gate_a_summary.csv", index=False)

    pred = d[["position", "aa", "aa_WT", "resistant"]].copy()
    pred["p_resistant_heldout"] = oof0["combined"]
    for f in FEATS:
        pred["score_%s_heldout" % f] = oof0[f]
    pred.to_csv(out / "tables" / "gate_a_heldout_predictions.csv", index=False)

    # all six azoles
    rows = []
    for drug in DRUGS:
        dd = table_for(dms, gem_long, fx, dist, drug).dropna(subset=FEATS).reset_index(drop=True)
        yy, gg, XX = dd.resistant.values, dd.position.values, dd[FEATS].values
        acc = {k: [] for k in ["combined"] + FEATS}
        for s in range(5):
            _, o = run_cv(XX, yy, gg, s)
            for k in acc:
                acc[k].append(roc_auc_score(yy, o[k]))
        r = {"drug": drug, "n": len(dd), "n_resistant": int(yy.sum()),
             "pct_resistant": round(100 * yy.mean(), 1)}
        for k in acc:
            r["auc_" + k] = round(float(np.mean(acc[k])), 3)
        bs = max(FEATS, key=lambda f: r["auc_" + f])
        r["best_single"], r["delta"] = bs, round(r["auc_combined"] - r["auc_" + bs], 3)
        rows.append(r)
    drugtab = pd.DataFrame(rows)
    drugtab.to_csv(out / "tables" / "gate_a_by_drug.csv", index=False)
    print("\n" + drugtab.to_string(index=False))

    # ---- Figure 1 ----
    style()
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.4), layout="constrained")
    ax = axes[0, 0]
    ax.plot([0, 1], [0, 1], color="#C8C8C8", lw=0.8, ls=":", zorder=1)
    for k, lab, col, ls, lw in [("combined", "Combined model", C_COMB, "-", 1.8),
                                ("gemme", NICE["gemme"], C_GEM, "--", 1.1),
                                ("dist_HEM", NICE["dist_HEM"], C_DIST, "-.", 1.1),
                                ("ddG", NICE["ddG"], C_DDG, (0, (1, 1.4)), 1.1)]:
        fpr, tpr, _ = roc_curve(y, oof0[k])
        ax.plot(fpr, tpr, color=col, lw=lw, ls=ls, zorder=3,
                label="%s  %.2f" % (lab, roc_auc_score(y, oof0[k])))
    ax.set(xlabel="False-positive rate", ylabel="True-positive rate",
           title="Combined model ranks best", xlim=(0, 1.02), ylim=(0, 1.02))
    ax.legend(loc="lower right", fontsize=8, handlelength=2.2, title="AUC", title_fontsize=8)

    ax = axes[0, 1]
    ax.hist(B["delta"], bins=40, color="#C4C4C4")
    ax.axvline(0, color="#444444", lw=1.0)
    ax.axvline(B["delta"].mean(), color=C_COMB, lw=1.8)
    ax.set(xlabel="\u0394AUC  (combined \u2212 %s alone)" % NICE[best].split()[0],
           ylabel="Bootstrap resamples", title="Margin is positive but small")
    ax.annotate("+%.3f\n95%% CI %+.3f to %+.3f" % (B["delta"].mean(),
                np.percentile(B["delta"], 2.5), np.percentile(B["delta"], 97.5)),
                xy=(0.03, 0.95), xycoords="axes fraction", ha="left", va="top",
                fontsize=8, color=C_COMB)

    ax = axes[1, 0]
    ax.hist(null, bins=25, color="#C4C4C4")
    ax.axvline(obs, color=C_COMB, lw=1.8)
    ax.set_xlim(0.38, 0.70)
    ax.annotate("shuffled labels\n(%d runs)" % N_PERM, xy=(0.50, ax.get_ylim()[1] * 0.95),
                ha="center", va="top", fontsize=8, color="#555555")
    ax.annotate("observed %.3f\np = %.3f" % (obs, perm_p), xy=(obs - 0.008, ax.get_ylim()[1] * 0.55),
                ha="right", va="top", fontsize=8, color=C_COMB)
    ax.set(xlabel="Held-out AUC", ylabel="Permutations",
           title="Signal is not an artefact of the split")

    ax = axes[1, 1]
    xs = np.arange(len(drugtab))
    ax.hlines(0.5, -0.5, len(drugtab) - 0.5, color="#C8C8C8", lw=0.8, ls=":")
    ax.vlines(xs, drugtab["auc_" + best], drugtab.auc_combined, color="#D6D6D6", lw=1.2)
    ax.scatter(xs, drugtab["auc_" + best], s=26, color=C_GEM, marker="s",
               label="%s alone" % NICE[best].split()[0], zorder=3)
    ax.scatter(xs, drugtab.auc_combined, s=30, color=C_COMB, marker="o",
               label="Combined model", zorder=4)
    ax.set_xticks(xs); ax.set_xticklabels(DRUG_SHORT)
    ax.set(xlim=(-0.5, len(drugtab) - 0.5), ylim=(0.48, 0.74),
           xlabel="Azole", ylabel="Held-out AUC", title="Same result for all six azoles")
    ax.legend(loc="lower right", fontsize=8)
    ax.text(0.02, 0.97, "\u2191 higher = better", transform=ax.transAxes,
            fontsize=8, color="#6B6B6B", ha="left", va="top")
    for axx, L in zip(axes.ravel(), "abcd"):
        letter(axx, L)
    axes[0, 0].margins(0.04); axes[1, 1].margins(x=0.04)
    fig.savefig(out / "figures" / "gate_a_generalization.png")
    plt.close(fig)

    # ---- Figure 2: calibration ----
    pp = oof0["combined"]
    qs = pd.qcut(pp, 10, labels=False, duplicates="drop")
    P = pd.DataFrame([{"mean_pred": pp[qs == b].mean(), "obs": y[qs == b].mean(),
                       "lo": wilson(int(y[qs == b].sum()), int((qs == b).sum()))[0],
                       "hi": wilson(int(y[qs == b].sum()), int((qs == b).sum()))[1],
                       "n": int((qs == b).sum())} for b in range(qs.max() + 1)])
    P.round(4).to_csv(out / "tables" / "gate_a_calibration.csv", index=False)
    print("\nBrier %.4f (base-rate model %.4f); highest probability given to any variant %.2f"
          % (brier_score_loss(y, pp), brier_score_loss(y, np.full_like(pp, y.mean())), pp.max()))

    fig, (ax, axh) = plt.subplots(2, 1, figsize=(3.5, 4.4), height_ratios=[3, 1],
                                  sharex=True, layout="constrained")
    ax.plot([0, 0.7], [0, 0.7], color="#C8C8C8", lw=0.9, ls=":", zorder=1)
    ax.errorbar(P.mean_pred, P.obs, yerr=[P.obs - P.lo, P.hi - P.obs], fmt="o", ms=4.5,
                color=C_COMB, ecolor="#D9A1A8", elinewidth=1.1, capsize=2, zorder=3)
    ax.axhline(y.mean(), color="#888888", lw=0.8, ls="--")
    ax.annotate("base rate %.2f" % y.mean(), xy=(0.66, y.mean()), xytext=(0, 3),
                textcoords="offset points", ha="right", va="bottom", fontsize=8, color="#666666")
    ax.set(ylabel="Observed fraction resistant", xlim=(0, 0.68), ylim=(0, 0.68),
           title="Honest on average,\nnever confident")
    axh.hist(pp, bins=40, color="#C4C4C4")
    axh.set(xlabel="Predicted probability (held-out position)", ylabel="Variants")
    fig.savefig(out / "figures" / "gate_a_calibration.png")
    plt.close(fig)

    print("\nWrote tables/ and figures/ under %s" % out)


if __name__ == "__main__":
    main()
