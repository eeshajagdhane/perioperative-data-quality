"""Phase 4: Analyze.

1. Descriptive statistics and a Spearman correlation view of the main numeric
   variables (Spearman because several variables, e.g. minutes below 65 mmHg,
   are strongly right-skewed).
2. One multivariable logistic regression:
     outcome    hypotension (cumulative >= 1 min with MAP < 65 mmHg)
     predictors age, sex, BMI, ASA class >= 3, emergency surgery,
                preoperative hypertension, anesthesia duration
   with missingness and collinearity (VIF) checks, odds ratios and 95% CIs.
   A sensitivity analysis refits the same model with stricter outcome
   definitions (>= 5 and >= 10 cumulative minutes).
3. Plain-English findings, generated from the numbers so each one can be re-run.

This is an exploratory analysis of associations in a single-centre sample.
Nothing here is causal or a clinical recommendation.

Run:  python src/04_analysis.py
"""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from sklearn.metrics import roc_auc_score
from statsmodels.stats.outliers_influence import variance_inflation_factor

from common import ROOT, PROCESSED, TABLES, FIGURES, ensure_dirs

# Variables for the descriptive/correlation view
NUMERIC = {
    "age": "Age (y)",
    "bmi": "BMI (kg/m²)",
    "anesthesia_duration_min": "Anesthesia duration (min)",
    "early_map": "Early MAP (mmHg)",
    "median_map": "Median MAP (mmHg)",
    "median_hr": "Median HR (bpm)",
    "map_lt65_min": "Time MAP < 65 (min)",
    "pct_time_map_lt65": "Time MAP < 65 (%)",
    "art_artifact_pct": "Artifact removed (%)",
}

# Model predictors, rescaled so odds ratios are per clinically readable unit
PREDICTORS = {
    "age_10y": "Age (per 10 years)",
    "sex_male": "Male sex",
    "bmi_5": "BMI (per 5 kg/m²)",
    "asa_ge3": "ASA class ≥ 3",
    "emop": "Emergency surgery",
    "preop_htn": "Preoperative hypertension",
    "duration_60min": "Anesthesia duration (per 60 min)",
}


def prepare(t):
    d = t[t["include_analysis"] == 1].copy()
    d["age_10y"] = d["age"] / 10
    d["bmi_5"] = d["bmi"] / 5
    d["asa_ge3"] = np.where(d["asa"].isna(), np.nan, (d["asa"] >= 3).astype(float))
    d["duration_60min"] = d["anesthesia_duration_min"] / 60
    # Stricter outcome definitions for the sensitivity analysis
    d["hypo_5min"] = (d["map_lt65_min"] >= 5).astype(int)
    d["hypo_10min"] = (d["map_lt65_min"] >= 10).astype(int)
    return d


# ---------------------------------------------------------------------------
# 1. Descriptives and correlation
# ---------------------------------------------------------------------------
def describe(d):
    desc = d[list(NUMERIC)].describe(percentiles=[0.25, 0.5, 0.75]).T
    desc.insert(0, "label", [NUMERIC[c] for c in desc.index])
    desc["missing_n"] = d[list(NUMERIC)].isna().sum()
    desc.round(2).to_csv(TABLES / "descriptive_stats.csv")

    cat = []
    for col in ["sex", "asa", "emop", "preop_htn", "preop_dm", "department", "approach", "hypotension"]:
        vc = d[col].value_counts(dropna=False)
        for k, v in vc.items():
            cat.append(dict(variable=col, level=k, n=int(v), pct=round(100 * v / len(d), 1)))
    pd.DataFrame(cat).to_csv(TABLES / "descriptive_categorical.csv", index=False)

    corr = d[list(NUMERIC)].corr(method="spearman")
    corr.round(3).to_csv(TABLES / "correlation_spearman.csv")
    return desc, corr


def plot_corr(corr):
    labels = [NUMERIC[c] for c in corr.columns]
    cmap = LinearSegmentedColormap.from_list("div", ["#257de0", "#efefef", "#ec4647"])  # blue-gray-red
    mask = np.triu(np.ones_like(corr, dtype=bool), k=0)            # lower triangle, no diagonal
    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    im = ax.imshow(np.ma.masked_where(mask, corr.values), cmap=cmap, vmin=-1, vmax=1)
    for i in range(len(corr)):
        for j in range(i):
            ax.text(j, i, f"{corr.values[i, j]:.2f}", ha="center", va="center", fontsize=7, color="#222222")
    ax.set_xticks(range(len(labels)), labels, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(labels)), labels, fontsize=8)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    cb.set_label("Spearman ρ", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    ax.set_title("Spearman correlations, main numeric variables", fontsize=10, loc="left")
    fig.tight_layout()
    fig.savefig(FIGURES / "fig_correlation.png", dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 2. Logistic regression
# ---------------------------------------------------------------------------
def missingness(d):
    cols = ["hypotension"] + list(PREDICTORS)
    m = pd.DataFrame({"n_missing": d[cols].isna().sum(), "pct_missing": (100 * d[cols].isna().mean()).round(1)})
    m.to_csv(TABLES / "model_missingness.csv")
    return m


def vif(cc):
    X = cc[list(PREDICTORS)].assign(const=1.0)
    out = pd.DataFrame({"predictor": list(PREDICTORS),
                        "label": [PREDICTORS[p] for p in PREDICTORS],
                        "VIF": [variance_inflation_factor(X.values, i) for i in range(len(PREDICTORS))]})
    out["VIF"] = out["VIF"].round(2)
    out.to_csv(TABLES / "vif.csv", index=False)
    return out


def fit(cc, outcome):
    formula = f"{outcome} ~ " + " + ".join(PREDICTORS)
    res = smf.logit(formula, data=cc).fit(disp=False)
    ci = res.conf_int()
    tab = pd.DataFrame({
        "predictor": list(PREDICTORS),
        "label": [PREDICTORS[p] for p in PREDICTORS],
        "odds_ratio": np.exp(res.params[list(PREDICTORS)]),
        "ci_low": np.exp(ci.loc[list(PREDICTORS), 0]),
        "ci_high": np.exp(ci.loc[list(PREDICTORS), 1]),
        "p_value": res.pvalues[list(PREDICTORS)],
    }).reset_index(drop=True)
    stats = dict(outcome=outcome, n=int(res.nobs), events=int(cc[outcome].sum()),
                 non_events=int((1 - cc[outcome]).sum()),
                 pseudo_r2_mcfadden=round(res.prsquared, 3),
                 auc_apparent=round(roc_auc_score(cc[outcome], res.predict(cc)), 3),
                 converged=bool(res.mle_retvals["converged"]))
    stats["events_per_variable"] = round(min(stats["events"], stats["non_events"]) / len(PREDICTORS), 1)
    return tab, stats


def main():
    ensure_dirs()
    t = pd.read_csv(PROCESSED / "analysis_table.csv")
    d = prepare(t)

    desc, corr = describe(d)
    plot_corr(corr)

    miss = missingness(d)
    cc = d.dropna(subset=["hypotension"] + list(PREDICTORS)).copy()   # complete-case analysis
    cc["hypotension"] = cc["hypotension"].astype(int)
    v = vif(cc)

    main_tab, main_stats = fit(cc, "hypotension")
    main_tab.round(4).to_csv(TABLES / "logistic_regression.csv", index=False)
    (TABLES / "logistic_regression_fit.json").write_text(json.dumps(main_stats, indent=2))

    sens = []
    for outcome, label in [("hypotension", ">= 1 min (primary)"), ("hypo_5min", ">= 5 min"),
                           ("hypo_10min", ">= 10 min")]:
        tab, st = fit(cc, outcome)
        tab.insert(0, "outcome_definition", label)
        tab["n"], tab["events"] = st["n"], st["events"]
        sens.append(tab)
    sens = pd.concat(sens)
    sens.round(4).to_csv(TABLES / "logistic_sensitivity.csv", index=False)

    findings = write_findings(d, cc, corr, main_tab, main_stats, sens, v)

    pd.set_option("display.width", 200)
    print("Descriptives (included cases, n=%d):" % len(d))
    print(desc[["label", "count", "mean", "50%", "25%", "75%", "missing_n"]].round(1).to_string())
    print("\nMissingness of model variables:\n", miss.to_string())
    print(f"\nComplete cases for the model: {len(cc)} of {len(d)}")
    print("\nVIF:\n", v.to_string(index=False))
    print("\nLogistic regression:\n", main_tab.round(3).to_string(index=False))
    print(json.dumps(main_stats, indent=2))
    print("\nSensitivity (OR by outcome definition):")
    print(sens.pivot_table(index="label", columns="outcome_definition", values="odds_ratio").round(2).to_string())
    print(sens.groupby("outcome_definition")[["n", "events"]].first().to_string())
    print("\n" + findings)


# ---------------------------------------------------------------------------
# 3. Findings, with every number filled in from the results above
# ---------------------------------------------------------------------------
def write_findings(d, cc, corr, tab, st, sens, v):
    r = tab.set_index("predictor")

    def orci(p, table=r):
        x = table.loc[p]
        ptxt = "p < 0.001" if x.p_value < 0.001 else f"p = {x.p_value:.3f}"
        return f"OR {x.odds_ratio:.2f}, 95% CI {x.ci_low:.2f}–{x.ci_high:.2f}, {ptxt}"

    sig = tab[(tab.ci_low > 1) | (tab.ci_high < 1)]
    nonsig = tab[~tab.predictor.isin(sig.predictor)]
    s10 = sens[sens.outcome_definition == ">= 10 min"].set_index("predictor")
    rho = corr.loc["early_map", "pct_time_map_lt65"]
    rho_dur = corr.loc["anesthesia_duration_min", "map_lt65_min"]

    lines = [
        "# Phase 4 findings (exploratory; associations only)",
        "",
        "Generated by `src/04_analysis.py`. Sample: %d VitalDB cases with usable arterial MAP; "
        "model uses %d complete cases. These are associations in a single-centre exploratory "
        "sample, not causal effects, and none is a clinical recommendation." % (len(d), st["n"]),
        "",
        f"1. **Hypotension was common.** {int(d.hypotension.sum())} of {len(d)} cases "
        f"({100 * d.hypotension.mean():.1f}%) had a cumulative ≥ 1 min with MAP < 65 mmHg. The median "
        f"time below 65 mmHg was {d.map_lt65_min.median():.1f} min (IQR {d.map_lt65_min.quantile(.25):.1f}–"
        f"{d.map_lt65_min.quantile(.75):.1f}), or {d.pct_time_map_lt65.median():.1f}% of monitored time.",
        "",
        f"2. **Longer anesthesia was associated with higher odds of hypotension** "
        f"({orci('duration_60min')}, per 60 min). Part of this is expected by construction: a longer case "
        f"has more time in which a 1-minute threshold can be crossed (Spearman ρ between duration and "
        f"minutes below 65 = {rho_dur:.2f}).",
        "",
    ]
    others = [p for p in sig.predictor if p != "duration_60min"]
    n = 3
    for p in others:
        direction = "higher" if r.loc[p, "odds_ratio"] > 1 else "lower"
        lines += [f"{n}. **{PREDICTORS[p]} was associated with {direction} odds of hypotension** ({orci(p)}).", ""]
        n += 1
    lines += [
        f"{n}. **Several plausible predictors showed no clear association in this sample:** "
        + "; ".join(f"{PREDICTORS[p]} ({orci(p)})" for p in nonsig.predictor)
        + f". With only {st['non_events']} cases without hypotension, the model can detect only "
        f"fairly large effects (≈{st['events_per_variable']} events per predictor), so wide CIs "
        f"are expected.",
        "",
    ]
    n += 1
    sig10 = s10[(s10.ci_low > 1) | (s10.ci_high < 1)].index
    lines += [
        f"{n}. **With a stricter ≥ 10-min definition** ({int(cc.hypo_10min.sum())} of {len(cc)} cases, "
        f"{100 * cc.hypo_10min.mean():.1f}%), the predictors whose 95% CI excluded 1 were: "
        + "; ".join(f"{PREDICTORS[p]} ({orci(p, s10)})" for p in sig10)
        + ". Results by definition are in `outputs/tables/logistic_sensitivity.csv`.",
        "",
        f"{n + 1}. **Early intraoperative MAP was inversely correlated with the share of time below "
        f"65 mmHg** (Spearman ρ = {rho:.2f}). This is descriptive only.",
        "",
        f"Model checks: n = {st['n']}, events = {st['events']}, non-events = {st['non_events']}, "
        f"max VIF = {v.VIF.max():.2f}, McFadden pseudo-R² = {st['pseudo_r2_mcfadden']}, apparent "
        f"AUC = {st['auc_apparent']} (not validated on held-out data). Early MAP was not used as a "
        f"predictor because it is measured inside the same window as the outcome.",
    ]
    text = "\n".join(lines) + "\n"
    (ROOT / "outputs" / "findings.md").write_text(text)
    return text


if __name__ == "__main__":
    main()
