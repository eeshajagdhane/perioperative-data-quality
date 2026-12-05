"""Phase 3: Clean.

Applies the Phase 2 rules (quality_rules.py) and builds one case-level
analysis table. Nothing is silently dropped: every correction is logged, and
all 400 cohort cases stay in the analysis table with an `include_analysis`
flag and a written reason when a case is not usable.

Cleaning actions
  Signals
    S01, S02 (MAP <= 0 or > 200)     -> set to missing, plus a 4-s buffer either side
                                         (BUF), because zeroing and flushes ramp in and out
                                         through values that look valid
    S05, S06, S11 (flatline, spike,
                   non-pulsatile)    -> set to missing
    S03, S04, S07 (NIBP / HR)        -> set to missing
    S08, S09 (gaps)                  -> left missing; no interpolation
    S10 (outside anesthesia window)  -> kept in the raw file, excluded from metrics
  Case fields
    C07 (ASA VI)                     -> asa set to missing (original kept in asa_original)
    C08 / C11 (unusable aneend)      -> anesthesia end replaced by recording end (caseend)
    C06, C10, C12                    -> no change, logged

Outputs
  data/processed/analysis_table.csv
  data/processed/clean_signals/<caseid>.csv.gz
  outputs/tables/cleaning_log_signals.csv    (rule, case, values changed)
  outputs/tables/cleaning_log_cases.csv      (rule, case, field, old, new)
  outputs/tables/cleaning_summary.csv        (totals per rule)

Run:  python src/03_clean.py
"""
import numpy as np
import pandas as pd

from common import ROOT, RAW, RAW_GRID, PROCESSED, TABLES, GRID_SECONDS, ensure_dirs
import quality_rules as qr

HYPO_MAP = 65            # mmHg; absolute threshold (Salmasi et al., Anesthesiology 2017)
HYPO_MIN_MINUTES = 1     # cumulative minutes below threshold to call a case hypotensive
EARLY_MAP_MINUTES = 5    # window for early intraoperative MAP
BUFFER_BINS = 2          # 2 bins x 2 s = 4 s either side of an S01/S02 value
MIN_COVERAGE_PCT = 50    # analysis needs valid MAP for >= 50% of the anesthesia window
CLEAN_DIR = PROCESSED / "clean_signals"


def dilate(mask, n):
    """Grow a boolean mask by n samples on each side."""
    if n == 0 or not mask.any():
        return mask
    arr = mask.to_numpy().astype(int)
    grown = np.convolve(arr, np.ones(2 * n + 1, dtype=int), mode="same") > 0
    return pd.Series(grown, index=mask.index)


# ---------------------------------------------------------------------------
# Case-level corrections
# ---------------------------------------------------------------------------
def correct_case(case, log):
    """Return a corrected copy of one clinical row and append to the log."""
    c = case.copy()
    c["asa_original"] = case["asa"]
    cid = int(case["caseid"])

    def note(rule, field, old, new, action):
        log.append(dict(caseid=cid, rule_id=rule, field=field, original_value=old,
                        new_value=new, action=action))

    one = case.to_frame().T  # rule functions expect a DataFrame
    hit = {rid: bool(fn(one).fillna(False).iloc[0]) for rid, _, _, _, fn in qr.CASE_RULES}

    if hit["C06"]:
        note("C06", "asa", None, None, "kept missing (not imputed)")
    if hit["C07"]:
        c["asa"] = np.nan
        note("C07", "asa", case["asa"], None, "set to missing: ASA VI unverifiable")
    if hit["C08"] or hit["C11"]:
        rule = "C08" if hit["C08"] else "C11"
        c["aneend"] = case["caseend"]
        note(rule, "aneend", case["aneend"], case["caseend"], "replaced by recording end (caseend)")
    if hit["C10"]:
        note("C10", "opend", case["opend"], case["opend"], "no change: op ends after anesthesia end")
    if hit["C12"]:
        note("C12", "aneend", case["aneend"], case["aneend"],
             "no change: metrics already capped at recording end")
    return c


# ---------------------------------------------------------------------------
# Signal cleaning and derived variables for one case
# ---------------------------------------------------------------------------
def clean_case(case, log, write=True):
    cid = int(case["caseid"])
    grid = pd.read_csv(RAW_GRID / f"{cid}.csv.gz")
    flags, wflags, _ = qr.signal_flags(grid, case)

    art = grid["art_mbp"].copy()
    hr = grid["hr"].copy()
    nibp = grid["nibp_mbp"].copy()
    removed_by = pd.Series("", index=grid.index)   # first rule that removed each ART value

    # Arterial MAP: impossible values, then a buffer, then flatlines and spikes
    buffer = dilate(flags["S01"] | flags["S02"], BUFFER_BINS) & ~(flags["S01"] | flags["S02"])
    buffer &= art.notna()
    for rid, mask in [("S01", flags["S01"]), ("S02", flags["S02"]), ("BUF", buffer),
                      ("S05", flags["S05"]), ("S06", flags["S06"]), ("S11", flags["S11"])]:
        newly = mask & art.notna()            # count only values not already removed
        removed_by[newly & (removed_by == "")] = rid
        art[newly] = np.nan
        log.append(dict(caseid=cid, rule_id=rid, variable="art_mbp",
                        action="set to missing", n_values=int(newly.sum())))

    for rid, var, series in [("S03", "nibp_mbp", nibp), ("S04", "hr", hr), ("S07", "hr", hr)]:
        newly = flags[rid] & series.notna()
        series[newly] = np.nan
        log.append(dict(caseid=cid, rule_id=rid, variable=var,
                        action="set to missing", n_values=int(newly.sum())))

    clean = pd.DataFrame({"time_s": grid["time_s"], "art_raw": grid["art_mbp"], "art_clean": art,
                          "hr_raw": grid["hr"], "hr_clean": hr, "nibp_mbp": nibp,
                          "in_window": qr.in_window(grid, case), "art_removed_by": removed_by})

    # Gap and window rules: nothing is changed, but they are logged
    for rid in ("S08", "S09"):
        log.append(dict(caseid=cid, rule_id=rid, variable="art_mbp",
                        action="left missing (no interpolation)", n_values=int(wflags[rid].sum())))
    log.append(dict(caseid=cid, rule_id="S10", variable="art_mbp",
                    action="excluded from intraoperative metrics", n_values=int(flags["S10"].sum())))

    if write:
        clean.to_csv(CLEAN_DIR / f"{cid}.csv.gz", index=False, compression="gzip")

    # ----- derived variables, computed only inside the anesthesia window -----
    wg = qr.window_grid(clean.rename(columns={"art_clean": "art_mbp"})[["time_s", "art_mbp", "hr_clean", "art_raw"]], case)
    m = wg["art_mbp"]
    minutes = GRID_SECONDS / 60
    window_min = len(wg) * minutes
    monitored_min = m.notna().sum() * minutes
    lt65_min = (m < HYPO_MAP).sum() * minutes
    first = m.first_valid_index()
    early = (m.loc[first:].iloc[: int(EARLY_MAP_MINUTES * 60 / GRID_SECONDS)].median()
             if first is not None else np.nan)
    recorded_in_win = wg["art_raw"].notna().sum()
    removed_in_win = recorded_in_win - m.notna().sum()

    return dict(
        caseid=cid,
        anesthesia_window_min=round(window_min, 1),
        art_monitored_min=round(monitored_min, 1),
        art_coverage_pct=round(100 * monitored_min / window_min, 1) if window_min else np.nan,
        art_artifact_pct=round(100 * removed_in_win / recorded_in_win, 2) if recorded_in_win else np.nan,
        map_lt65_min=round(lt65_min, 1),
        pct_time_map_lt65=round(100 * lt65_min / monitored_min, 2) if monitored_min else np.nan,
        hypotension=int(lt65_min >= HYPO_MIN_MINUTES) if monitored_min else np.nan,
        early_map=early,
        median_map=m.median(),
        median_hr=wg["hr_clean"].median(),
    )


# ---------------------------------------------------------------------------
# Evidence behind the two rule revisions (S01 bound, S11), so the numbers
# quoted in docs/data_quality_rules.md are reproducible
# ---------------------------------------------------------------------------
def rule_evidence(cohort):
    map_bins = [-1000, 0, 10, 20, 30, 40, 50, 65, 1000]
    pp_bins = [-1000, 0, 2, 5, 10, 15, 20, 25, 30, 1000]
    map_counts = pd.Series(0, index=pd.cut([], map_bins).categories)
    pp_counts = pd.Series(0, index=pd.cut([], pp_bins).categories)
    n_valid = n_pp_low = n_lt65 = n_lt65_pp_low = n_clean = n_clean_lt40 = 0
    for _, case in cohort.iterrows():
        grid = pd.read_csv(RAW_GRID / f"{case.caseid}.csv.gz")
        win = qr.in_window(grid, case)
        a = grid["art_mbp"]
        # raw in-window arterial MAP values up to 200 mmHg, in 10-mmHg bands
        raw = a[win & a.notna() & (a <= qr.MAP_RANGE[1])]
        map_counts += pd.cut(raw, map_bins).value_counts().reindex(map_counts.index, fill_value=0)
        # pulse pressure among otherwise-valid in-window readings
        valid = win & qr.art_valid(a)
        pp = (grid["art_sbp"] - grid["art_dbp"])[valid].dropna()
        pp_counts += pd.cut(pp, pp_bins).value_counts().reindex(pp_counts.index, fill_value=0)
        n_valid += len(pp)
        n_pp_low += int((pp < qr.PP_MIN).sum())
        low = a[valid].loc[pp.index] < 65
        n_lt65 += int(low.sum())
        n_lt65_pp_low += int((pp[low] < qr.PP_MIN).sum())
        c = pd.read_csv(CLEAN_DIR / f"{case.caseid}.csv.gz")
        cv = c.loc[c["in_window"], "art_clean"].dropna()
        n_clean += len(cv)
        n_clean_lt40 += int((cv < 40).sum())
    pd.DataFrame({"band_mmHg": map_counts.index.astype(str), "n_samples": map_counts.values}).to_csv(
        TABLES / "evidence_art_map_bands.csv", index=False)
    pd.DataFrame({"band_mmHg": pp_counts.index.astype(str), "n_samples": pp_counts.values}).to_csv(
        TABLES / "evidence_pulse_pressure_bands.csv", index=False)
    ev = pd.DataFrame([
        ("pct_valid_readings_pp_below_5", round(100 * n_pp_low / n_valid, 2)),
        ("pct_map_below_65_readings_pp_below_5", round(100 * n_lt65_pp_low / n_lt65, 2)),
        ("pct_clean_in_window_map_below_40", round(100 * n_clean_lt40 / n_clean, 2)),
    ], columns=["metric", "value"])
    ev.to_csv(TABLES / "evidence_rule_revisions.csv", index=False)
    return ev


def lower_bound_sensitivity(cohort):
    """How much do results depend on the S01 lower bound? Re-run cleaning
    (without writing files) at several bounds and compare the outcome."""
    original_low, original_pp = qr.ART_MAP_LOW, qr.PP_MIN
    rows = []
    # (S01 bound, S11 on?)  0.5 ~ the original "MAP <= 0" rule (values are integers)
    for low, s11 in [(0.5, True), (10, True), (20, True), (30, True), (20, False), (0.5, False)]:
        qr.ART_MAP_LOW = low
        qr.PP_MIN = original_pp if s11 else -np.inf     # -inf switches S11 off
        res = pd.DataFrame([clean_case(correct_case(c, []), [], write=False)
                            for _, c in cohort.iterrows()])
        res = res[res["art_coverage_pct"] >= MIN_COVERAGE_PCT]
        rows.append(dict(s01_lower_bound_mmHg=low, s11_applied=s11, n_included=len(res),
                         hypotension_pct=round(100 * res["hypotension"].mean(), 1),
                         median_map_lt65_min=res["map_lt65_min"].median(),
                         median_early_map=res["early_map"].median(),
                         p25_early_map=res["early_map"].quantile(0.25)))
    qr.ART_MAP_LOW, qr.PP_MIN = original_low, original_pp
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Data dictionary (written from the final table, so missingness is computed)
# ---------------------------------------------------------------------------
# name: (type, unit, definition, source field(s), allowed range)
DICTIONARY = {
    "caseid": ("integer", "-", "VitalDB case identifier", "caseid", "1-6388"),
    "age": ("numeric", "years", "Age at surgery", "age", "18-100"),
    "sex": ("categorical", "-", "Sex as recorded (M/F)", "sex", "M, F"),
    "sex_male": ("binary", "-", "1 if sex == M", "sex", "0, 1"),
    "height": ("numeric", "cm", "Height", "height", "120-220"),
    "weight": ("numeric", "kg", "Weight", "weight", "30-250"),
    "bmi": ("numeric", "kg/m^2", "Body-mass index as recorded (checked against weight/height^2, rule C05)", "bmi", "12-70"),
    "asa": ("ordinal", "-", "ASA physical status after cleaning; ASA VI set to missing (rule C07)", "asa", "1-5"),
    "asa_original": ("ordinal", "-", "ASA physical status as recorded, before cleaning", "asa", "1-6"),
    "emop": ("binary", "-", "1 = emergency operation", "emop", "0, 1"),
    "department": ("categorical", "-", "Surgical department", "department", "4 levels"),
    "approach": ("categorical", "-", "Surgical approach", "approach", "Open, Videoscopic, Robotic"),
    "optype": ("categorical", "-", "Operation type category", "optype", "as recorded"),
    "preop_htn": ("binary", "-", "1 = preoperative hypertension", "preop_htn", "0, 1"),
    "preop_dm": ("binary", "-", "1 = preoperative diabetes mellitus", "preop_dm", "0, 1"),
    "anesthesia_duration_min": ("numeric", "min", "aneend - anestart; aneend replaced by caseend where unusable (rules C08/C11)", "anestart, aneend, caseend", "> 0, <= 1440"),
    "anesthesia_window_min": ("numeric", "min", "Length of the anesthesia window that overlaps the recording (the denominator for coverage)", "anestart, aneend, caseend, track times", "> 0"),
    "art_monitored_min": ("numeric", "min", "Minutes in the anesthesia window with a valid (cleaned) arterial MAP", f"{'Solar8000/ART_MBP'}", ">= 0"),
    "art_coverage_pct": ("numeric", "%", "art_monitored_min / anesthesia_window_min x 100", "derived", "0-100"),
    "art_artifact_pct": ("numeric", "%", "Recorded in-window arterial MAP samples removed by cleaning, as % of recorded in-window samples", "derived", "0-100"),
    "map_lt65_min": ("numeric", "min", "Cumulative minutes in the anesthesia window with cleaned arterial MAP < 65 mmHg (2-s samples x 2 s)", "Solar8000/ART_MBP", ">= 0"),
    "pct_time_map_lt65": ("numeric", "%", "map_lt65_min / art_monitored_min x 100", "derived", "0-100"),
    "hypotension": ("binary", "-", "1 if map_lt65_min >= 1 min (MAP < 65 mmHg for a cumulative >= 1 min). Threshold and cumulative-minutes exposure follow Salmasi et al., Anesthesiology 2017;126:47-65", "derived", "0, 1"),
    "early_map": ("numeric", "mmHg", "Median cleaned arterial MAP in the first 5 min of valid arterial monitoring within the anesthesia window. Post-induction: a pre-induction baseline exists for only a few cases", "Solar8000/ART_MBP", "20-200"),
    "median_map": ("numeric", "mmHg", "Median cleaned arterial MAP in the anesthesia window", "Solar8000/ART_MBP", "20-200"),
    "median_hr": ("numeric", "bpm", "Median cleaned heart rate in the anesthesia window", "Solar8000/HR", "1-250"),
    "include_analysis": ("binary", "-", f"1 if art_coverage_pct >= {MIN_COVERAGE_PCT}; cases are flagged, never dropped", "derived", "0, 1"),
    "exclusion_reason": ("text", "-", "Why include_analysis is 0 (blank otherwise)", "derived", "-"),
}


def write_dictionary(t):
    lines = ["# Data dictionary: `data/processed/analysis_table.csv`", "",
             "One row per cohort case (n = %d). Generated by `src/03_clean.py`; " % len(t) +
             "missingness and observed ranges are computed from the table each run.", "",
             "Time-based variables use the cleaned 2-second arterial MAP signal (Phase 3) "
             "restricted to the anesthesia window. Source fields are VitalDB clinical-table "
             "columns or track names.", "",
             "| Variable | Type | Unit | Definition | Source field | Allowed range | Observed range | Missing % |",
             "|---|---|---|---|---|---|---|---|"]
    for col in t.columns:
        typ, unit, desc, src, allowed = DICTIONARY[col]
        s = t[col]
        if pd.api.types.is_numeric_dtype(s) and s.notna().any():
            obs = f"{s.min():g} to {s.max():g}"
        else:
            obs = f"{s.nunique()} values"
        miss = 100 * (s.isna() | (s.astype(str) == "")).mean() if col != "exclusion_reason" else np.nan
        miss_txt = "-" if col == "exclusion_reason" else f"{miss:.1f}"
        lines.append(f"| `{col}` | {typ} | {unit} | {desc} | {src} | {allowed} | {obs} | {miss_txt} |")
    (ROOT / "docs" / "data_dictionary.md").write_text("\n".join(lines) + "\n")


def main():
    ensure_dirs()
    CLEAN_DIR.mkdir(exist_ok=True)
    cases = pd.read_csv(RAW / "cases.csv.gz")
    ids = pd.read_csv(RAW / "cohort_caseids.csv")["caseid"]
    cohort = cases[cases["caseid"].isin(ids)].reset_index(drop=True)

    case_log, sig_log, rows = [], [], []
    for _, case in cohort.iterrows():
        c = correct_case(case, case_log)
        metrics = clean_case(c, sig_log)
        rows.append({**c[["caseid", "age", "sex", "height", "weight", "bmi", "asa", "asa_original",
                          "emop", "department", "approach", "optype", "preop_htn", "preop_dm",
                          "anestart", "aneend"]].to_dict(), **metrics})

    t = pd.DataFrame(rows)
    t["anesthesia_duration_min"] = ((t["aneend"] - t["anestart"]) / 60).round(1)
    t["sex_male"] = (t["sex"] == "M").astype(int)
    t = t.drop(columns=["anestart", "aneend"])

    # Analysis inclusion: flag, never drop
    t["include_analysis"] = 1
    t["exclusion_reason"] = ""
    low = t["art_coverage_pct"].isna() | (t["art_coverage_pct"] < MIN_COVERAGE_PCT)
    t.loc[low, "include_analysis"] = 0
    t.loc[low, "exclusion_reason"] = f"valid arterial MAP for < {MIN_COVERAGE_PCT}% of anesthesia window"
    t.loc[low & t["art_artifact_pct"].isna(), "exclusion_reason"] = "no arterial MAP recorded in anesthesia window"
    t.loc[low & (t["art_artifact_pct"] == 100), "exclusion_reason"] = (
        "arterial track present but every in-window value was artifact (line likely not transducing)")
    t.to_csv(PROCESSED / "analysis_table.csv", index=False)
    write_dictionary(t)

    sig_log = pd.DataFrame(sig_log)
    sig_log = sig_log[sig_log["n_values"] > 0]
    sig_log.to_csv(TABLES / "cleaning_log_signals.csv", index=False)
    case_log = pd.DataFrame(case_log)
    case_log.to_csv(TABLES / "cleaning_log_cases.csv", index=False)

    summary = (sig_log.groupby(["rule_id", "variable", "action"])
               .agg(values_changed=("n_values", "sum"), cases=("caseid", "nunique")).reset_index())
    summary.to_csv(TABLES / "cleaning_summary.csv", index=False)

    evidence = rule_evidence(cohort)
    sens = lower_bound_sensitivity(cohort)
    sens.to_csv(TABLES / "sensitivity_map_lower_bound.csv", index=False)

    print(summary.to_string(index=False))
    print("\nRule-revision evidence:")
    print(evidence.to_string(index=False))
    print("\nSensitivity to the S01 lower bound:")
    print(sens.to_string(index=False))
    print("\nCase-level corrections:")
    print(case_log.to_string(index=False))
    print(f"\nAnalysis table: {len(t)} cases, {int(t.include_analysis.sum())} included, "
          f"{int((t.include_analysis == 0).sum())} flagged out ({t.exclusion_reason[t.include_analysis == 0].iloc[0] if (t.include_analysis == 0).any() else ''})")
    inc = t[t.include_analysis == 1]
    print(f"Hypotension (>= {HYPO_MIN_MINUTES} min MAP < {HYPO_MAP}) in included cases: "
          f"{int(inc.hypotension.sum())}/{len(inc)} ({100 * inc.hypotension.mean():.1f}%)")
    print(inc[["map_lt65_min", "pct_time_map_lt65", "early_map", "art_coverage_pct",
               "art_artifact_pct", "anesthesia_duration_min"]].describe().round(1).to_string())


if __name__ == "__main__":
    main()
