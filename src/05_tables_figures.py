"""Phase 5: Publication-style tables and figures.

Tables (CSV + Word-ready HTML + PNG image)
  Table 1  patient and case characteristics, overall and by hypotension
  Table 2  multivariable logistic regression (odds ratios, 95% CI, p)

Figures (PNG at 300 dpi + vector PDF)
  fig1_cohort_flow          cohort selection and analysis flow
  fig2_dq_flags_by_rule     data-quality flags by rule (re-drawn from Phase 2 output)
  fig3_time_map_lt65        distribution of time with MAP < 65 mmHg
  fig4_forest_plot          odds ratios with 95% CIs
  fig5_example_case         one case's MAP before and after cleaning

Word: open table1.html in a browser, copy, paste into Word (keeps the table).
Run:  python src/05_tables_figures.py
"""
import importlib.util

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.patches import FancyBboxPatch
import numpy as np
import pandas as pd
from scipy import stats

from common import ROOT, RAW, PROCESSED, TABLES, FIGURES, ensure_dirs

# Journal style: small sans-serif type, no top/right spines, thin lines
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
    "axes.spines.right": False, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
    "ytick.major.width": 0.6, "savefig.dpi": 300, "savefig.bbox": "tight",
})
BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN = "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"
INK, GREY = "#222222", "#9a9a9a"


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(FIGURES / f"{name}.{ext}")
    plt.close(fig)


def fmt_p(p):
    if pd.isna(p):
        return ""
    return "<0.001" if p < 0.001 else f"{p:.3f}"


# ---------------------------------------------------------------------------
# Table 1
# ---------------------------------------------------------------------------
def median_iqr(s):
    return f"{s.median():.1f} ({s.quantile(.25):.1f}–{s.quantile(.75):.1f})"


def n_pct(mask, denom):
    return f"{int(mask.sum())} ({100 * mask.sum() / denom:.1f})"


def cat_test(d, col):
    """Chi-square test; Fisher's exact for a 2x2 table with any expected count < 5."""
    tab = pd.crosstab(d[col], d["hypotension"])
    if tab.shape[0] < 2:
        return np.nan, ""
    chi2, p, _, expected = stats.chi2_contingency(tab, correction=False)
    if tab.shape == (2, 2) and (expected < 5).any():
        return stats.fisher_exact(tab)[1], "Fisher"
    if (expected < 5).any():
        return p, "χ² (expected < 5 in some cells)"
    return p, "χ²"


def table1(d):
    groups = {"Overall": d, "Hypotension": d[d.hypotension == 1], "No hypotension": d[d.hypotension == 0]}
    rows = []

    def add(label, values, p=np.nan, test=""):
        rows.append({"Characteristic": label, **values, "p-value": fmt_p(p), "Test": test})

    header = {k: f"n = {len(g)}" for k, g in groups.items()}
    add("", header)

    continuous = [("age", "Age, years"), ("bmi", "BMI, kg/m²"),
                  ("anesthesia_duration_min", "Anesthesia duration, min"),
                  ("early_map", "Early intraoperative MAP, mmHg")]
    for col, label in continuous:
        p = stats.mannwhitneyu(groups["Hypotension"][col].dropna(),
                               groups["No hypotension"][col].dropna()).pvalue
        add(f"{label}, median (IQR)", {k: median_iqr(g[col]) for k, g in groups.items()}, p, "Mann–Whitney U")

    binary = [("sex_male", "Male sex"), ("emop", "Emergency surgery"),
              ("preop_htn", "Preoperative hypertension"), ("preop_dm", "Preoperative diabetes")]
    for col, label in binary:
        p, test = cat_test(d, col)
        add(f"{label}, n (%)", {k: n_pct(g[col] == 1, len(g)) for k, g in groups.items()}, p, test)

    for col, label, levels in [
        ("asa_cat", "ASA physical status, n (%)", ["1", "2", "3", "4", "Missing"]),
        ("department", "Department, n (%)", sorted(d.department.unique())),
        ("approach", "Surgical approach, n (%)", ["Open", "Videoscopic", "Robotic"]),
    ]:
        test_d = d[d[col] != "Missing"] if col == "asa_cat" else d
        p, test = cat_test(test_d, col)
        add(label, {k: "" for k in groups}, p, test)
        for lv in levels:
            add(f"    {lv}", {k: n_pct(g[col] == lv, len(g)) for k, g in groups.items()})

    t1 = pd.DataFrame(rows)
    return t1


# ---------------------------------------------------------------------------
# Table 2
# ---------------------------------------------------------------------------
def table2():
    r = pd.read_csv(TABLES / "logistic_regression.csv")
    fit = pd.read_json(TABLES / "logistic_regression_fit.json", typ="series")
    t2 = pd.DataFrame({
        "Predictor": r["label"],
        "Odds ratio": r["odds_ratio"].map("{:.2f}".format),
        "95% CI": [f"{a:.2f}–{b:.2f}" for a, b in zip(r["ci_low"], r["ci_high"])],
        "p-value": r["p_value"].map(fmt_p),
    })
    note = (f"Multivariable logistic regression. Outcome: cumulative ≥ 1 min with MAP < 65 mmHg. "
            f"n = {fit['n']} complete cases ({fit['events']} with hypotension, {fit['non_events']} without). "
            f"McFadden pseudo-R² = {fit['pseudo_r2_mcfadden']}; apparent AUC = {fit['auc_apparent']}.")
    return t2, note, r


def write_html(df, path, title, note):
    html = (f"<html><head><meta charset='utf-8'><style>"
            "body{font-family:Arial,sans-serif;font-size:10pt} table{border-collapse:collapse}"
            "th,td{padding:3px 8px;text-align:left} thead th{border-top:1.5px solid #000;"
            "border-bottom:1px solid #000} tbody tr:last-child td{border-bottom:1.5px solid #000}"
            "</style></head><body>"
            f"<p><b>{title}</b></p>{df.to_html(index=False, border=0, escape=True)}"
            f"<p style='font-size:9pt'>{note}</p></body></html>")
    path.write_text(html, encoding="utf-8")


def table_image(df, path, title, note, col_widths):
    nrows = len(df) + 1
    fig_h = 0.2 * nrows + 0.8
    fig, ax = plt.subplots(figsize=(sum(col_widths), fig_h))
    ax.axis("off")
    fracs = [w / sum(col_widths) for w in col_widths]          # matplotlib wants axis fractions
    tbl = ax.table(cellText=df.values, colLabels=df.columns, colWidths=fracs,
                   cellLoc="left", colLoc="left", bbox=[0, 0.55 / fig_h, 1, 1 - 0.55 / fig_h])
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(7.5)
    for (r, c), cell in tbl.get_celld().items():
        cell.set_edgecolor("white")
        if r == 0:
            cell.set_text_props(weight="bold")
            cell.visible_edges = "B"
            cell.set_edgecolor(INK)
    ax.set_title(title, loc="left", fontsize=9, weight="bold")
    fig.text(0.01, 0.01, note, fontsize=6.5, wrap=True, va="bottom")
    fig.savefig(path)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def fig_cohort_flow(flow, t, n_model):
    n_inc = int(t.include_analysis.sum())
    n_excl = len(t) - n_inc
    reasons = t.loc[t.include_analysis == 0, "exclusion_reason"].value_counts()
    main = [(f"VitalDB open dataset\nn = {flow.n_remaining[0]:,}", None)]
    # short box labels, in the same order as the steps in cohort_flow.csv
    keep_text = ["Adults (age ≥ 18 y)", "General anesthesia", "Arterial MAP track present",
                 f"Random sample (seed 42)"]
    excl_text = ["Age < 18 years", "Not general anesthesia",
                 "No arterial MAP track", "Not sampled"]
    for i in range(1, len(flow)):
        main.append((f"{keep_text[i - 1]}\nn = {flow.n_remaining[i]:,}",
                     f"{excl_text[i - 1]}\nn = {flow.n_excluded[i]:,}"))
    short = {"no arterial MAP recorded in anesthesia window": "no arterial MAP in anesthesia window",
             "arterial track present but every in-window value was artifact (line likely not transducing)":
             "all in-window arterial values were artifact"}
    reason_lines = "\n".join(f"{v}: {short.get(k, k)}" for k, v in reasons.items())
    main.append((f"Analysis sample (usable arterial MAP)\nn = {n_inc}",
                 f"Flagged, not analysed: n = {n_excl}\n{reason_lines}"))
    main.append((f"Regression (complete cases)\nn = {n_model}", f"Missing ASA class\nn = {n_inc - n_model}"))

    fig, ax = plt.subplots(figsize=(7.2, 7.4))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, len(main) * 1.25)
    ax.axis("off")
    for i, (txt, ex) in enumerate(main):
        y = (len(main) - i - 0.5) * 1.25
        ax.add_patch(FancyBboxPatch((0.3, y - 0.38), 3.8, 0.76, boxstyle="round,pad=0.02",
                                    fc="white", ec=INK, lw=0.7))
        ax.text(2.2, y, txt, ha="center", va="center", fontsize=7.5)
        if i < len(main) - 1:
            ax.annotate("", xy=(2.2, y - 1.25 + 0.39), xytext=(2.2, y - 0.39),
                        arrowprops=dict(arrowstyle="-|>", lw=0.7, color=INK))
        if ex:
            yb = y + 0.62
            ax.add_patch(FancyBboxPatch((4.9, yb - 0.38), 5.0, 0.76, boxstyle="round,pad=0.02",
                                        fc="#f5f5f5", ec=GREY, lw=0.6))
            ax.text(7.4, yb, ex, ha="center", va="center", fontsize=6.5, wrap=True)
            ax.annotate("", xy=(4.9, yb), xytext=(2.2, yb),
                        arrowprops=dict(arrowstyle="-|>", lw=0.6, color=GREY))
    ax.set_title("Figure 1. Cohort selection", loc="left")
    save(fig, "fig1_cohort_flow")


def fig_dq_flags():
    spec = importlib.util.spec_from_file_location("qc", ROOT / "src" / "02_quality_checks.py")
    qc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(qc)
    summary = pd.read_csv(TABLES / "data_quality_summary.csv")
    n_adults = summary.loc[summary.population.str.startswith("All adult"), "n_cases_checked"].iloc[0]
    n_cohort = summary.loc[summary.level == "signal", "n_cases_checked"].iloc[0]
    out = qc.plot_flags(summary, n_adults, n_cohort)
    # keep a numbered copy alongside the Phase 2 file
    img = plt.imread(out)
    fig, ax = plt.subplots(figsize=(11, 4.8))
    ax.imshow(img)
    ax.axis("off")
    save(fig, "fig2_dq_flags_by_rule")


def fig_time_lt65(d):
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9))
    ax = axes[0]
    ax.hist(d.map_lt65_min, bins=np.arange(0, d.map_lt65_min.max() + 5, 5), color=BLUE,
            edgecolor="white", linewidth=0.5)
    med = d.map_lt65_min.median()
    ax.axvline(med, color=INK, lw=0.8, ls="--")
    ax.text(med + 3, ax.get_ylim()[1] * 0.92, f"median {med:.1f} min", fontsize=7)
    ax.set_xlabel("Cumulative time with MAP < 65 mmHg (min)")
    ax.set_ylabel("Cases (n)")
    ax.set_title("A. Minutes below 65 mmHg", loc="left")

    ax = axes[1]
    ax.hist(d.pct_time_map_lt65, bins=np.arange(0, 85, 2.5), color=BLUE, edgecolor="white", linewidth=0.5)
    med = d.pct_time_map_lt65.median()
    ax.axvline(med, color=INK, lw=0.8, ls="--")
    ax.text(med + 2, ax.get_ylim()[1] * 0.92, f"median {med:.1f}%", fontsize=7)
    ax.set_xlabel("Monitored anesthesia time with MAP < 65 mmHg (%)")
    ax.set_ylabel("Cases (n)")
    ax.set_title("B. Share of monitored time", loc="left")
    fig.suptitle(f"Figure 3. Time with MAP < 65 mmHg (n = {len(d)})", x=0.01, ha="left", fontsize=9)
    fig.tight_layout()
    save(fig, "fig3_time_map_lt65")


def fig_forest(r, fit):
    r = r.iloc[::-1].reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(6.4, 3.0))
    y = np.arange(len(r))
    ax.errorbar(r.odds_ratio, y, xerr=[r.odds_ratio - r.ci_low, r.ci_high - r.odds_ratio],
                fmt="o", color=BLUE, ecolor=BLUE, elinewidth=1.2, capsize=0, markersize=5)
    ax.axvline(1, color=GREY, lw=0.7, ls="--")
    ax.set_xscale("log")
    ticks = [0.25, 0.5, 1, 2, 4]
    ax.set_xticks(ticks, [str(t) for t in ticks])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_yticks(y, r.label)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    for yi, row in r.iterrows():
        ax.text(5.6, yi, f"{row.odds_ratio:.2f} ({row.ci_low:.2f}–{row.ci_high:.2f})",
                va="center", fontsize=7)
    ax.text(5.6, len(r) - 0.3, "OR (95% CI)", fontsize=7, weight="bold")
    ax.set_xlim(0.15, 5.2)
    ax.set_xlabel("Odds ratio for intraoperative hypotension (log scale)")
    ax.set_title(f"Figure 4. Multivariable logistic regression (n = {fit['n']}, "
                 f"{fit['events']} events)", loc="left")
    save(fig, "fig4_forest_plot")


def pick_example(t):
    """Deterministic choice: the shortest included case in which all six arterial
    cleaning rules removed values inside the anesthesia window."""
    needed = {"S01", "S02", "BUF", "S05", "S06", "S11"}
    best = None
    for cid in t.loc[t.include_analysis == 1].sort_values("anesthesia_window_min").caseid:
        d = pd.read_csv(PROCESSED / "clean_signals" / f"{cid}.csv.gz")
        found = set(d.loc[d.in_window, "art_removed_by"].dropna())
        if needed <= found:
            best = (cid, d)
            break
    return best


def fig_example(t, cases):
    cid, d = pick_example(t)
    c = cases.set_index("caseid").loc[cid]
    # pulse pressure in this case: low-MAP segment vs normal stretches (evidence for rule S11)
    g = pd.read_csv(RAW / "grid_2s" / f"{cid}.csv.gz")[["time_s", "art_sbp", "art_dbp"]]
    m = d.merge(g, on="time_s")
    m = m[m.in_window]
    pp = m.art_sbp - m.art_dbp
    seg = m.art_raw.between(20, 40)
    pd.DataFrame([dict(caseid=cid,
                       median_pp_when_raw_map_20_40=pp[seg].median(),
                       median_pp_when_raw_map_ge_65=pp[m.art_raw >= 65].median(),
                       median_hr_when_raw_map_20_40=m.hr_clean[seg].median(),
                       n_samples_raw_map_20_40=int(seg.sum()))]).to_csv(
        TABLES / "evidence_example_case_pulse_pressure.csv", index=False)
    d["t_min"] = d.time_s / 60
    rule_style = {"S01": (ORANGE, "S01 MAP < 20 mmHg"), "S02": (AQUA, "S02 MAP > 200 mmHg"),
                  "BUF": (YELLOW, "Buffer around S01/S02"), "S05": (MAGENTA, "S05 Flatline ≥ 60 s"),
                  "S06": (GREEN, "S06 Spike > 40 mmHg/2 s"),
                  "S11": ("#6a4ce2", "S11 Non-pulsatile (PP < 5 mmHg)")}

    fig, axes = plt.subplots(2, 1, figsize=(7.2, 4.6), sharex=True, sharey=True)
    for ax in axes:
        ax.axvspan(c.anestart / 60, c.aneend / 60, color="#f2f2f2", zorder=0)
        ax.axhline(65, color=INK, lw=0.6, ls="--", zorder=1)
        ax.set_ylabel("MAP (mmHg)")
    ax = axes[0]
    ax.plot(d.t_min, d.art_raw, color=GREY, lw=0.6, zorder=2)
    for rid, (col, label) in rule_style.items():
        m = d.art_removed_by == rid
        ax.scatter(d.t_min[m], d.art_raw[m], s=6, color=col, label=f"{label} (n = {int(m.sum())})", zorder=3)
    ax.set_title(f"A. Raw arterial MAP, case {cid}: removed values coloured by rule", loc="left")
    ax.legend(fontsize=6.5, frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.04))
    ax = axes[1]
    ax.plot(d.t_min, d.art_clean.where(d.in_window), color=BLUE, lw=0.7, zorder=2)
    ax.set_title("B. Cleaned arterial MAP used for analysis (anesthesia window only)", loc="left")
    ax.set_xlabel("Time from start of recording (min)")
    ax.text(c.anestart / 60 + 1, 5, "anesthesia window (shaded)", fontsize=6.5, color=INK)
    ax.text(d.t_min.max(), 67, "65 mmHg", fontsize=6.5, ha="right", va="bottom")
    lo = min(-20, np.nanmin(d.art_raw))
    hi = max(220, np.nanmax(d.art_raw))
    axes[0].set_ylim(lo - 5, hi + 5)
    fig.suptitle("Figure 5. Example case before and after cleaning", x=0.01, ha="left", fontsize=9)
    fig.tight_layout(h_pad=2.2)
    save(fig, "fig5_example_case")
    return cid


def main():
    ensure_dirs()
    t = pd.read_csv(PROCESSED / "analysis_table.csv")
    cases = pd.read_csv(RAW / "cases.csv.gz")
    flow = pd.read_csv(TABLES / "cohort_flow.csv")
    d = t[t.include_analysis == 1].copy()
    d["hypotension"] = d["hypotension"].astype(int)
    d["asa_cat"] = d["asa"].map(lambda x: "Missing" if pd.isna(x) else str(int(x)))

    t1 = table1(d)
    t1.to_csv(TABLES / "table1.csv", index=False)
    note1 = ("Values are median (IQR) or n (%). Hypotension: cumulative ≥ 1 min with arterial MAP < 65 mmHg "
             "during anesthesia. p-values compare the two groups (Mann–Whitney U; χ² or Fisher's exact). "
             "ASA test excludes missing. Early MAP: median of the first 5 min of valid arterial monitoring.")
    small = t1.loc[t1.Test.str.contains("expected < 5"), "Characteristic"].str.replace(", n (%)", "")
    if len(small):
        note1 += (" " + " and ".join(small) + " have cells with expected counts < 5, so their χ² "
                  "p-values are approximate.")
    write_html(t1.drop(columns="Test"), TABLES / "table1.html", "Table 1. Patient and case characteristics", note1)
    table_image(t1.drop(columns="Test"), TABLES / "table1.png", "Table 1. Patient and case characteristics",
                note1, [3.6, 1.7, 1.7, 1.7, 0.7])

    t2, note2, r = table2()
    t2.to_csv(TABLES / "table2.csv", index=False)
    write_html(t2, TABLES / "table2.html", "Table 2. Factors associated with intraoperative hypotension", note2)
    table_image(t2, TABLES / "table2.png", "Table 2. Factors associated with intraoperative hypotension",
                note2, [2.6, 0.9, 1.1, 0.8])

    fit = pd.read_json(TABLES / "logistic_regression_fit.json", typ="series")
    fig_cohort_flow(flow, t, int(fit["n"]))
    fig_dq_flags()
    fig_time_lt65(d)
    fig_forest(r, fit)
    cid = fig_example(t, cases)

    print(t1.to_string(index=False))
    print("\n", t2.to_string(index=False))
    print(f"\nExample case: {cid}")
    print("Figures:", sorted(p.name for p in FIGURES.glob("fig[0-9]*.png")))


if __name__ == "__main__":
    main()
