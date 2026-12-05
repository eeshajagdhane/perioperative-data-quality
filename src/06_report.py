"""Phase 6: Summary numbers and one-page PDF.

Reads the outputs of Phases 1-5 and
  1. writes outputs/key_numbers.json - every headline number quoted in the
     README, methods and one-pager, so each can be traced to a re-runnable file;
  2. draws outputs/one_pager.pdf (US letter) with matplotlib only.

Run:  python src/06_report.py
"""
import json
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from common import ROOT, RAW, PROCESSED, TABLES, FIGURES

OUT = ROOT / "outputs"


def collect():
    flow = pd.read_csv(TABLES / "cohort_flow.csv")
    dq = pd.read_csv(TABLES / "data_quality_summary.csv")
    clean = pd.read_csv(TABLES / "cleaning_summary.csv")
    t = pd.read_csv(PROCESSED / "analysis_table.csv")
    reg = pd.read_csv(TABLES / "logistic_regression.csv").set_index("predictor")
    fit = json.loads((TABLES / "logistic_regression_fit.json").read_text())
    sens = pd.read_csv(TABLES / "logistic_sensitivity.csv")
    inc = t[t.include_analysis == 1]

    sig = dq[dq.level == "signal"].set_index("rule_id")
    adults = dq[dq.population.str.startswith("All adult")].set_index("rule_id")
    art_removed = clean[(clean.variable == "art_mbp") & (clean.action == "set to missing")]

    def orci(rid, table=reg):
        r = table.loc[rid]
        return {"or": round(r.odds_ratio, 2), "ci_low": round(r.ci_low, 2),
                "ci_high": round(r.ci_high, 2), "p": round(r.p_value, 4)}

    s10 = sens[sens.outcome_definition == ">= 10 min"].set_index("predictor")
    k = {
        "vitaldb_cases": int(flow.n_remaining.iloc[0]),
        "eligible_cases": int(flow.n_remaining.iloc[-2]),
        "cohort_cases": int(flow.n_remaining.iloc[-1]),
        "adult_cases_checked": int(adults.n_cases_checked.iloc[0]),
        "n_case_rules": int((dq.level == "case").sum() / 2),
        "n_signal_rules": int((dq.level == "signal").sum()),
        "adult_missing_asa": int(adults.loc["C06", "n_cases_flagged"]),
        "adult_op_outside_window": int(adults.loc["C10", "n_cases_flagged"]),
        "adult_asa6": int(adults.loc["C07", "n_cases_flagged"]),
        "signal_cases_flagged": {r: int(sig.loc[r, "n_cases_flagged"]) for r in sig.index},
        "signal_rows_flagged": {r: int(sig.loc[r, "n_rows_flagged"]) for r in sig.index},
        "art_values_removed": int(art_removed.values_changed.sum()),
        "median_artifact_pct_per_case": round(float(inc.art_artifact_pct.median()), 1),
        "included_cases": int(len(inc)),
        "flagged_out_cases": int((t.include_analysis == 0).sum()),
        "hypotension_n": int(inc.hypotension.sum()),
        "hypotension_pct": round(100 * float(inc.hypotension.mean()), 1),
        "median_min_lt65": round(float(inc.map_lt65_min.median()), 1),
        "iqr_min_lt65": [round(float(inc.map_lt65_min.quantile(q)), 1) for q in (.25, .75)],
        "median_pct_time_lt65": round(float(inc.pct_time_map_lt65.median()), 1),
        "model": fit,
        "or_age_10y": orci("age_10y"),
        "or_duration_60min": orci("duration_60min"),
        "or_preop_htn": orci("preop_htn"),
        "or_preop_htn_10min_def": orci("preop_htn", s10),
        "or_duration_10min_def": orci("duration_60min", s10),
    }
    cases = pd.read_csv(RAW / "cases.csv.gz")
    asa6 = cases[(cases.age >= 18) & (cases.asa == 6)]
    top = asa6.subjectid.value_counts()
    k["asa6_top_subject_cases"] = int(top.iloc[0])
    k["max_vif"] = float(pd.read_csv(TABLES / "vif.csv").VIF.max())
    sens_lb = pd.read_csv(TABLES / "sensitivity_map_lower_bound.csv").set_index(
        ["s01_lower_bound_mmHg", "s11_applied"])
    k["hypotension_pct_if_s01_bound_0"] = float(sens_lb.loc[(0.5, True), "hypotension_pct"])
    k["hypotension_pct_without_s11"] = float(sens_lb.loc[(20, False), "hypotension_pct"])
    k["hypotension_pct_original_rules"] = float(sens_lb.loc[(0.5, False), "hypotension_pct"])
    k["p25_early_map_original_rules"] = float(sens_lb.loc[(0.5, False), "p25_early_map"])
    (OUT / "key_numbers.json").write_text(json.dumps(k, indent=2))
    return k


def one_pager(k):
    fig = plt.figure(figsize=(8.5, 11))
    W = 112  # wrap width (characters) for body text

    def block(y, title, body, size=8.6):
        fig.text(0.07, y, title, fontsize=10.5, weight="bold", color="#1b3a6b", va="top")
        y -= 0.022
        for para in body:
            lines = textwrap.wrap(para, W)
            fig.text(0.07, y, "\n".join(lines), fontsize=size, va="top", linespacing=1.35)
            y -= 0.0158 * len(lines) + 0.006
        return y - 0.008

    s, r = k["signal_cases_flagged"], k["signal_rows_flagged"]
    m = k["model"]
    a, d, h = k["or_age_10y"], k["or_duration_60min"], k["or_preop_htn_10min_def"]

    fig.text(0.07, 0.965, "Data Quality and Intraoperative Hypotension in VitalDB",
             fontsize=13, weight="bold", va="top")
    fig.text(0.07, 0.94, "Exploratory, educational analysis of the VitalDB open dataset (CC BY 4.0). "
             "Associations only; no clinical recommendations.", fontsize=8, style="italic", va="top")

    y = 0.91
    y = block(y, "Question", [
        "How much of a routinely recorded intraoperative blood-pressure signal is artifact, what causes it, "
        "and after cleaning, which patient and case factors are associated with intraoperative hypotension?"])
    y = block(y, "Data", [
        f"VitalDB: {k['vitaldb_cases']:,} surgical cases from one Korean academic hospital. Adults under general "
        f"anesthesia with an arterial line track: {k['eligible_cases']:,}; random sample of "
        f"{k['cohort_cases']} (seed 42). Monitor tracks (arterial MAP, systolic/diastolic, cuff MAP, heart "
        f"rate) aligned on a 2-second grid."])
    y = block(y, "Quality checks: what was found", [
        f"{k['n_case_rules']} case-level and {k['n_signal_rules']} signal-level documented rules, each with an "
        f"ID, threshold, reason and likely root cause. Case rules on all {k['adult_cases_checked']:,} adult "
        f"cases: ASA class missing in {k['adult_missing_asa']}; operation ending after anesthesia in "
        f"{k['adult_op_outside_window']}; ASA VI in {k['adult_asa6']} ({k['asa6_top_subject_cases']} from one "
        f"subject with repeated operations, "
        f"likely carried forward).",
        f"Signals ({k['cohort_cases']} cases): transducer at/near zero in {s['S01']} cases, line flushes "
        f"(> 200 mmHg) in {s['S02']}, non-pulsatile pressure in {s['S11']}, flatlines in {s['S05']}, mid-case "
        f"gaps in {s['S08']}. {k['art_values_removed']:,} arterial values removed and logged; median "
        f"{k['median_artifact_pct_per_case']}% of each case's in-window recording.",
        f"Two rules were revised after checking the results: the zero bound was raised to 20 mmHg, and a "
        f"pulse-pressure rule was added when a before/after plot exposed flat, non-pulsatile segments. "
        f"Under the original rules (MAP ≤ 0 bound, no pulse-pressure check), hypotension incidence would "
        f"read {k['hypotension_pct_original_rules']}% instead of {k['hypotension_pct']}%."])

    # Figure
    img = plt.imread(FIGURES / "fig5_example_case.png")
    h_in = 0.27
    ax = fig.add_axes([0.07, y - h_in, 0.86, h_in])
    ax.imshow(img)
    ax.axis("off")
    y = y - h_in - 0.012

    y = block(y, "Main finding (association, exploratory)", [
        f"After cleaning, {k['hypotension_n']} of {k['included_cases']} cases ({k['hypotension_pct']}%) had MAP "
        f"< 65 mmHg for a cumulative ≥ 1 min (median {k['median_min_lt65']} min). In a multivariable logistic "
        f"model (n = {m['n']}, {m['events']} events, max VIF {k['max_vif']:.2f}), older age (OR {a['or']:.2f} per 10 y, 95% CI "
        f"{a['ci_low']:.2f}–{a['ci_high']:.2f}) and longer anesthesia (OR {d['or']:.2f} per hour, {d['ci_low']:.2f}–"
        f"{d['ci_high']:.2f}) were associated with hypotension. With a ≥ 10-min definition, preoperative "
        f"hypertension was also associated (OR {h['or']:.2f}, {h['ci_low']:.2f}–{h['ci_high']:.2f})."])
    block(y, "Limitations", [
        f"Single centre, one population; {m['n']}-case exploratory sample; rule-based artifact detection with "
        f"working thresholds and inferred (not verified) root causes; the duration association is partly "
        f"built into a cumulative-time outcome; no external validation. Data: Lee HC et al., Sci Data "
        f"2022;9:279. Definition: Salmasi V et al., Anesthesiology 2017;126:47-65."], size=8)
    fig.savefig(OUT / "one_pager.pdf")
    plt.close(fig)


def main():
    k = collect()
    one_pager(k)
    print(json.dumps(k, indent=2))


if __name__ == "__main__":
    main()
