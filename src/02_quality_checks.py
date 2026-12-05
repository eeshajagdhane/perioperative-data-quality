"""Phase 2: Find problematic data.

Applies the rules in quality_rules.py and reports, for every rule, how many
rows (samples) and cases are flagged, grouped by likely root cause.

Case-level rules are run on two populations:
  - all adult cases in the VitalDB table (n = 6,331), to test the rules on
    the whole source, and
  - the 400-case study cohort, which is what Phase 3 cleans.
Signal-level rules are run on the cohort (the only cases whose tracks we have).

Outputs
  outputs/tables/data_quality_summary.csv       one row per rule x population
  outputs/tables/data_quality_root_causes.csv   one row per root cause
  outputs/tables/flatline_sensitivity.csv       flatline counts at other thresholds
  outputs/figures/fig_dq_flags_by_rule.png      flags by rule, coloured by root cause
  data/processed/dq_case_flags.csv              case x case-rule flags (cohort)
  data/processed/dq_signal_flag_counts.csv      case x signal-rule flagged-sample counts

Run:  python src/02_quality_checks.py
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from common import RAW, RAW_GRID, TABLES, FIGURES, PROCESSED, ensure_dirs
import quality_rules as qr

ROOT_CAUSE_COLORS = {          # validated categorical palette (colour-blind safe order)
    qr.ARTIFACT: "#257de0",
    qr.INPUT: "#f47230",
    qr.MISSING: "#00b894",
    qr.WINDOW: "#f2a600",
}

REASONING = {
    qr.ARTIFACT: "Values that are not physically plausible as sustained readings (MAP < 20, HR > 250), values frozen for minutes, "
                 "or jumps no circulation can make in 2 s point to the measuring system: an arterial line "
                 "being zeroed, flushed, clamped or disconnected, or ECG noise (e.g. electrocautery).",
    qr.INPUT: "These fields are typed or charted by people. A value outside a physically possible "
              "range, or an end time before a start time, is most likely a keying or charting error, "
              "not a measurement.",
    qr.MISSING: "The value was never recorded: a blank field at entry, or no samples from a monitor "
                "that was connected before and after (line disconnected, transport, monitor paused).",
    qr.WINDOW: "The readings themselves can be real, but they were taken before induction or after "
               "emergence, so they do not describe the intraoperative period being studied.",
}


# ---------------------------------------------------------------------------
# Case-level checks
# ---------------------------------------------------------------------------
def run_case_rules(cases, population):
    flags = pd.DataFrame({"caseid": cases["caseid"]})
    rows = []
    for rid, desc, thr, cause, fn in qr.CASE_RULES:
        flags[rid] = fn(cases).fillna(False).astype(bool).values
        n = int(flags[rid].sum())
        rows.append(dict(rule_id=rid, level="case", variable="clinical table", description=desc,
                         threshold=thr, root_cause=cause, population=population,
                         n_rows_checked=len(cases), n_rows_flagged=n,
                         n_cases_checked=len(cases), n_cases_flagged=n))
    return pd.DataFrame(rows), flags


# ---------------------------------------------------------------------------
# Signal-level checks
# ---------------------------------------------------------------------------
def run_signal_rules(cohort_cases):
    per_case = []                         # flagged-sample counts per case
    checked = {r[0]: 0 for r in qr.SIGNAL_RULES}
    flat_sens = {s: [0, 0] for s in (30, 60, 120, 300)}   # threshold -> [rows, cases]

    for _, case in cohort_cases.iterrows():
        grid = pd.read_csv(RAW_GRID / f"{case.caseid}.csv.gz")
        flags, wflags, wg = qr.signal_flags(grid, case)

        counts = {"caseid": case.caseid}
        for rid in qr.GRID_RULES:
            counts[rid] = int(flags[rid].sum())
        for rid in qr.WINDOW_RULES:
            counts[rid] = int(wflags[rid].sum())
        per_case.append(counts)

        # denominators: samples that each rule could look at
        n_art, n_nibp, n_hr = (int(grid[c].notna().sum()) for c in ("art_mbp", "nibp_mbp", "hr"))
        for rid, n in dict(S01=n_art, S02=n_art, S03=n_nibp, S04=n_hr, S05=n_art, S06=n_art,
                           S07=n_hr, S08=len(wg), S09=len(wg), S10=n_art, S11=n_art).items():
            checked[rid] += n

        for sec in flat_sens:
            n = int(qr.flatline(grid["art_mbp"], qr.art_valid(grid["art_mbp"]), min_seconds=sec).sum())
            flat_sens[sec][0] += n
            flat_sens[sec][1] += int(n > 0)

    per_case = pd.DataFrame(per_case)
    rows = []
    for rid, desc, thr, cause, var in qr.SIGNAL_RULES:
        rows.append(dict(rule_id=rid, level="signal", variable=var, description=desc, threshold=thr,
                         root_cause=cause, population=f"Study cohort (n={len(cohort_cases)})",
                         n_rows_checked=int(checked[rid]), n_rows_flagged=int(per_case[rid].sum()),
                         n_cases_checked=len(cohort_cases), n_cases_flagged=int((per_case[rid] > 0).sum())))
    sens = pd.DataFrame([dict(flatline_threshold_s=k, rows_flagged=v[0], cases_flagged=v[1])
                         for k, v in flat_sens.items()])
    return pd.DataFrame(rows), per_case, sens


# ---------------------------------------------------------------------------
# Figure: flags by rule
# ---------------------------------------------------------------------------
def plot_flags(summary, n_adults, n_cohort):
    case_df = summary[(summary.level == "case") & summary.population.str.startswith("All adult")]
    sig_df = summary[summary.level == "signal"]

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8), gridspec_kw={"width_ratios": [1, 1]})
    panels = [(axes[0], case_df, f"A. Case-level rules\n(all adult VitalDB cases, n = {n_adults:,})"),
              (axes[1], sig_df, f"B. Signal-level rules\n(study cohort, n = {n_cohort})")]
    for ax, df, title in panels:
        df = df.iloc[::-1]                                   # first rule at the top
        labels = [f"{r.rule_id}  {r.description}" for r in df.itertuples()]
        colors = [ROOT_CAUSE_COLORS[c] for c in df.root_cause]
        ax.barh(labels, df.n_cases_flagged, color=colors, height=0.6, edgecolor="white", linewidth=2)
        xmax = max(df.n_cases_flagged.max(), 1)
        for y, v in enumerate(df.n_cases_flagged):           # direct value labels (text ink, not series colour)
            ax.text(v + xmax * 0.01, y, f"{v}", va="center", fontsize=8, color="#333333")
        ax.set_xlim(0, xmax * 1.15)
        ax.set_xlabel("Cases flagged (n)")
        ax.set_title(title, fontsize=10, loc="left")
        ax.tick_params(axis="y", labelsize=8, length=0)
        ax.tick_params(axis="x", labelsize=8)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.grid(axis="x", color="#e6e6e6", linewidth=0.6)
        ax.set_axisbelow(True)

    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in ROOT_CAUSE_COLORS.values()]
    fig.legend(handles, ROOT_CAUSE_COLORS.keys(), loc="lower center", ncol=4, frameon=False,
               fontsize=8, title="Likely root cause", title_fontsize=8)
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    out = FIGURES / "fig_dq_flags_by_rule.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def main():
    ensure_dirs()
    cases = pd.read_csv(RAW / "cases.csv.gz")
    ids = pd.read_csv(RAW / "cohort_caseids.csv")["caseid"]
    adults = cases[cases["age"] >= 18].reset_index(drop=True)
    cohort = cases[cases["caseid"].isin(ids)].reset_index(drop=True)

    case_all, _ = run_case_rules(adults, f"All adult cases (n={len(adults)})")
    case_coh, case_flags = run_case_rules(cohort, f"Study cohort (n={len(cohort)})")
    sig, sig_counts, sens = run_signal_rules(cohort)

    summary = pd.concat([case_all, case_coh, sig], ignore_index=True)
    summary["pct_rows_flagged"] = (100 * summary.n_rows_flagged / summary.n_rows_checked).round(3)
    summary["pct_cases_flagged"] = (100 * summary.n_cases_flagged / summary.n_cases_checked).round(2)
    summary["suggested_solution"] = summary.root_cause.map(qr.SOLUTIONS)
    summary.to_csv(TABLES / "data_quality_summary.csv", index=False)

    # Root-cause roll-up for the cohort: a case counts once per cause
    any_case = case_flags.set_index("caseid")
    any_sig = sig_counts.set_index("caseid") > 0
    cause_rows = []
    for cause in qr.SOLUTIONS:
        c_rules = [r[0] for r in qr.CASE_RULES if r[3] == cause]
        s_rules = [r[0] for r in qr.SIGNAL_RULES if r[3] == cause]
        flagged = pd.Series(False, index=any_case.index)
        if c_rules:
            flagged |= any_case[c_rules].any(axis=1)
        if s_rules:
            flagged |= any_sig[s_rules].any(axis=1)
        cause_rows.append(dict(root_cause=cause, rules=", ".join(c_rules + s_rules),
                               cohort_cases_flagged=int(flagged.sum()),
                               cohort_signal_rows_flagged=int(sig_counts[s_rules].sum().sum()) if s_rules else 0,
                               reasoning=REASONING[cause], suggested_solution=qr.SOLUTIONS[cause]))
    causes = pd.DataFrame(cause_rows)
    causes.to_csv(TABLES / "data_quality_root_causes.csv", index=False)
    sens.to_csv(TABLES / "flatline_sensitivity.csv", index=False)
    case_flags.to_csv(PROCESSED / "dq_case_flags.csv", index=False)
    sig_counts.to_csv(PROCESSED / "dq_signal_flag_counts.csv", index=False)

    fig = plot_flags(summary, len(adults), len(cohort))

    pd.set_option("display.width", 200)
    print(summary[["rule_id", "population", "n_rows_flagged", "pct_rows_flagged",
                   "n_cases_flagged", "pct_cases_flagged", "root_cause"]].to_string(index=False))
    print("\nRoot causes (cohort):")
    print(causes[["root_cause", "rules", "cohort_cases_flagged", "cohort_signal_rows_flagged"]].to_string(index=False))
    print("\nFlatline sensitivity:")
    print(sens.to_string(index=False))
    print("\nFigure:", fig)


if __name__ == "__main__":
    main()
