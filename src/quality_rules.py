"""Data-quality rules (field edits), shared by 02_quality_checks.py and 03_clean.py.

Every rule has an ID, a description, a threshold, a root cause and a suggested
fix. The full reasoning is in docs/data_quality_rules.md.

Case-level rules take the clinical table and return a boolean Series
(True = case flagged). Signal-level rules take one case's 2-second grid plus
that case's clinical row and return a boolean Series over grid rows
(True = sample flagged).
"""
import numpy as np
import pandas as pd

from common import GRID_SECONDS

# ---------------------------------------------------------------------------
# Thresholds (one place, so they are easy to change and to cite)
# ---------------------------------------------------------------------------
AGE_RANGE = (18, 100)        # adult cohort; >100 y is implausible here
HEIGHT_RANGE = (120, 220)    # cm
WEIGHT_RANGE = (30, 250)     # kg
BMI_RANGE = (12, 70)         # kg/m^2
BMI_TOLERANCE = 1.0          # kg/m^2 allowed difference vs weight/height^2
ASA_VALID = {1, 2, 3, 4, 5}  # ASA VI (brain-dead organ donor) is valid but unexpected
MAX_ANESTHESIA_S = 24 * 3600
CASEEND_TOLERANCE_S = 3600   # anesthesia may end slightly after recording stops

MAP_RANGE = (0, 200)         # mmHg; value must be > 0 and <= 200
ART_MAP_LOW = 20             # mmHg; arterial MAP < 20 with a heart rhythm = transducer at/near zero
HR_RANGE = (0, 250)          # bpm;  value must be > 0 and <= 250
FLATLINE_S = 60              # identical ART MAP for >= 60 s
SPIKE_MAP = 40               # mmHg change within one 2-s step
SPIKE_HR = 40                # bpm change within one 2-s step
GAP_S = 60                   # ART MAP missing for >= 60 s inside the anesthesia window
PP_MIN = 5                   # mmHg; arterial pulse pressure (SBP - DBP) below this = non-pulsatile

ARTIFACT = "Sensor or line artifact"
INPUT = "Data-entry or input error"
MISSING = "Missing data"
WINDOW = "Out-of-window recording"

SOLUTIONS = {
    ARTIFACT: "Run an automated artifact filter at the monitor or warehouse level and alert "
              "staff when the arterial line reads impossible, flat or spiking values.",
    INPUT: "Add hard validation ranges and start-before-end checks to the entry form so "
           "impossible values and inconsistent timestamps cannot be saved.",
    MISSING: "Make key fields (ASA class, demographics) mandatory at entry and report "
             "monitoring gaps to the team so line disconnections are documented.",
    WINDOW: "Store the anesthesia start/end markers with the signal and restrict "
            "intraoperative metrics to that window automatically.",
}


def _outside(s, lo, hi):
    """True where a value is outside [lo, hi] (missing values are NOT flagged here)."""
    return (s < lo) | (s > hi)


# ---------------------------------------------------------------------------
# Case-level rules
# ---------------------------------------------------------------------------
def _bmi_bad(c):
    calc = c["weight"] / (c["height"] / 100) ** 2
    return _outside(c["bmi"], *BMI_RANGE) | ((c["bmi"] - calc).abs() > BMI_TOLERANCE)


CASE_RULES = [
    # (id, description, threshold, root cause, function)
    ("C01", "Missing age, height, weight or BMI", "any of the four is blank", MISSING,
     lambda c: c[["age", "height", "weight", "bmi"]].isna().any(axis=1)),
    ("C02", "Age outside adult plausible range", f"age < {AGE_RANGE[0]} or > {AGE_RANGE[1]} y", INPUT,
     lambda c: _outside(c["age"], *AGE_RANGE)),
    ("C03", "Height outside plausible range", f"< {HEIGHT_RANGE[0]} or > {HEIGHT_RANGE[1]} cm", INPUT,
     lambda c: _outside(c["height"], *HEIGHT_RANGE)),
    ("C04", "Weight outside plausible range", f"< {WEIGHT_RANGE[0]} or > {WEIGHT_RANGE[1]} kg", INPUT,
     lambda c: _outside(c["weight"], *WEIGHT_RANGE)),
    ("C05", "BMI implausible or inconsistent with height/weight",
     f"< {BMI_RANGE[0]} or > {BMI_RANGE[1]}, or differs from weight/height^2 by > {BMI_TOLERANCE}",
     INPUT, _bmi_bad),
    ("C06", "Missing ASA class", "asa is blank", MISSING,
     lambda c: c["asa"].isna()),
    ("C07", "ASA class outside 1-5", "asa not in {1,2,3,4,5} (when present)", INPUT,
     lambda c: c["asa"].notna() & ~c["asa"].isin(ASA_VALID)),
    ("C08", "Anesthesia end missing or not after start", "aneend blank or aneend <= anestart", INPUT,
     lambda c: c["aneend"].isna() | (c["aneend"] <= c["anestart"])),
    ("C09", "Operation end not after start", "opend <= opstart", INPUT,
     lambda c: c["opend"] <= c["opstart"]),
    ("C10", "Operation outside anesthesia window", "opstart < anestart or opend > aneend", INPUT,
     lambda c: (c["opstart"] < c["anestart"]) | (c["opend"] > c["aneend"])),
    ("C11", "Anesthesia duration implausibly long", "aneend - anestart > 24 h", INPUT,
     lambda c: (c["aneend"] - c["anestart"]) > MAX_ANESTHESIA_S),
    ("C12", "Anesthesia ends long after recording ends", "aneend > caseend + 1 h", INPUT,
     lambda c: c["aneend"] > c["caseend"] + CASEEND_TOLERANCE_S),
]


def valid_window(case_row):
    """The anesthesia window (start, end) in seconds, or None if it is unusable."""
    a0, a1 = case_row["anestart"], case_row["aneend"]
    if pd.isna(a0) or pd.isna(a1) or a1 <= a0 or (a1 - a0) > MAX_ANESTHESIA_S:
        return None
    return a0, a1


# ---------------------------------------------------------------------------
# Signal-level rules (one case at a time)
# ---------------------------------------------------------------------------
def impossible(s, lo, hi):
    """Physiologically impossible: <= lo or > hi (lo is exclusive, e.g. MAP <= 0)."""
    return s.notna() & ((s <= lo) | (s > hi))


def art_valid(s):
    """Arterial MAP values that pass the range rules S01/S02 (20 <= MAP <= 200)."""
    return s.notna() & (s >= ART_MAP_LOW) & (s <= MAP_RANGE[1])


def hr_valid(s):
    """Heart-rate values that pass the range rule S04 (0 < HR <= 250)."""
    return s.notna() & (s > HR_RANGE[0]) & (s <= HR_RANGE[1])


def flatline(s, valid, min_seconds=FLATLINE_S):
    """Runs of identical, otherwise-valid values lasting >= min_seconds.

    A run is broken by a change in value or by a missing sample. Applied to the
    arterial line only: the cuff (NIBP) value is intentionally held between
    measurements, so it is always "flat" and this rule would be meaningless.
    """
    ok = s.where(valid)
    run_id = (ok != ok.shift()).cumsum()          # new id whenever value changes (NaN != NaN)
    run_len = ok.groupby(run_id).transform("size")
    return ok.notna() & (run_len * GRID_SECONDS >= min_seconds)


def spike(s, valid, max_jump):
    """A valid sample that differs from the previous valid sample (2 s earlier) by > max_jump."""
    ok = s.where(valid)
    return (ok.diff().abs() > max_jump).fillna(False)


def non_pulsatile(grid):
    """Otherwise-valid arterial MAP whose pulse pressure is < PP_MIN.

    A line that is transducing a beating heart shows a gap between systolic
    and diastolic pressure. A pulse pressure near zero while MAP looks plausible
    means a flat, non-pulsatile signal: transducer open to air, clamped line or
    a severely damped system. Samples without SBP or DBP are not flagged.
    """
    pp = grid["art_sbp"] - grid["art_dbp"]
    return art_valid(grid["art_mbp"]) & pp.notna() & (pp < PP_MIN)


def in_window(grid, case_row):
    w = valid_window(case_row)
    if w is None:
        return pd.Series(False, index=grid.index)
    t = grid["time_s"]
    return (t >= w[0]) & (t <= w[1])


def out_of_window(grid, case_row, col="art_mbp"):
    """Recorded (non-missing) samples before anesthesia start or after anesthesia end."""
    if valid_window(case_row) is None:
        return pd.Series(False, index=grid.index)
    return grid[col].notna() & ~in_window(grid, case_row)


def window_grid(grid, case_row):
    """Return the grid restricted to the anesthesia window and the recording,
    with every 2-s bin present (so missing stretches show up as NaN rows)."""
    w = valid_window(case_row)
    if w is None:
        return grid.iloc[0:0]
    start = max(np.ceil(w[0] / GRID_SECONDS) * GRID_SECONDS, grid["time_s"].min())
    end = min(w[1], case_row["caseend"], grid["time_s"].max())
    bins = np.arange(start, end + 1, GRID_SECONDS)
    return grid.set_index("time_s").reindex(bins).rename_axis("time_s").reset_index()


def gaps(wgrid, col="art_mbp", min_seconds=GAP_S):
    """Missing stretches lasting >= min_seconds (on the window grid from window_grid).

    Returns two masks, because the two kinds of missingness have different causes:
      mid    - gaps between the first and last recorded sample (monitoring interrupted)
      edges  - missing time before the first or after the last recorded sample
               (line placed after induction, or removed before emergence)
    """
    miss = wgrid[col].isna()
    run_id = (miss != miss.shift()).cumsum()
    run_len = miss.groupby(run_id).transform("size")
    long_gap = miss & (run_len * GRID_SECONDS >= min_seconds)
    observed = wgrid[col].notna()
    if not observed.any():
        return long_gap & False, long_gap   # never monitored: all edge
    first, last = observed.idxmax(), observed[::-1].idxmax()
    inside = (wgrid.index > first) & (wgrid.index < last)
    return long_gap & inside, long_gap & ~inside


SIGNAL_RULES = [
    # (id, description, threshold, root cause, variable)
    ("S01", "Arterial MAP below 20 mmHg (transducer at or near zero)", f"MAP < {ART_MAP_LOW} mmHg", ARTIFACT, "art_mbp"),
    ("S02", "Arterial MAP above physiological maximum", f"MAP > {MAP_RANGE[1]} mmHg", ARTIFACT, "art_mbp"),
    ("S03", "Cuff (NIBP) MAP physiologically impossible", f"MAP <= {MAP_RANGE[0]} or > {MAP_RANGE[1]} mmHg", ARTIFACT, "nibp_mbp"),
    ("S04", "Heart rate physiologically impossible", f"HR <= {HR_RANGE[0]} or > {HR_RANGE[1]} bpm", ARTIFACT, "hr"),
    ("S05", "Arterial MAP flatline", f"identical value for >= {FLATLINE_S} s", ARTIFACT, "art_mbp"),
    ("S06", "Arterial MAP spike", f"change > {SPIKE_MAP} mmHg within {GRID_SECONDS} s", ARTIFACT, "art_mbp"),
    ("S07", "Heart rate spike", f"change > {SPIKE_HR} bpm within {GRID_SECONDS} s", ARTIFACT, "hr"),
    ("S08", "Arterial MAP gap during monitoring", f"missing >= {GAP_S} s between first and last reading", MISSING, "art_mbp"),
    ("S09", "Arterial MAP not yet / no longer monitored", f"missing >= {GAP_S} s at start or end of anesthesia", MISSING, "art_mbp"),
    ("S10", "Arterial MAP recorded outside anesthesia window", "time < anestart or > aneend", WINDOW, "art_mbp"),
    ("S11", "Arterial MAP non-pulsatile", f"pulse pressure (SBP - DBP) < {PP_MIN} mmHg", ARTIFACT, "art_mbp"),
]
GRID_RULES = ["S01", "S02", "S03", "S04", "S05", "S06", "S07", "S10", "S11"]   # aligned to the raw grid
WINDOW_RULES = ["S08", "S09"]                                            # aligned to the window grid


def signal_flags(grid, case_row):
    """Apply every signal rule to one case.

    Returns (flags, wflags, wgrid):
      flags  - DataFrame aligned to `grid`, one boolean column per rule in GRID_RULES
      wflags - DataFrame aligned to the window grid (every 2-s bin present), S08 and S09
      wgrid  - that window grid
    """
    a, hi = grid["art_mbp"], MAP_RANGE[1]
    f = pd.DataFrame(index=grid.index)
    f["S01"] = a.notna() & (a < ART_MAP_LOW)
    f["S02"] = a.notna() & (a > hi)
    f["S03"] = impossible(grid["nibp_mbp"], *MAP_RANGE)
    f["S04"] = impossible(grid["hr"], *HR_RANGE)
    f["S05"] = flatline(a, art_valid(a))
    f["S06"] = spike(a, art_valid(a), SPIKE_MAP)
    f["S07"] = spike(grid["hr"], hr_valid(grid["hr"]), SPIKE_HR)
    f["S10"] = out_of_window(grid, case_row)
    f["S11"] = non_pulsatile(grid)
    wg = window_grid(grid, case_row)
    mid, edges = gaps(wg)
    wflags = pd.DataFrame({"time_s": wg["time_s"], "S08": mid, "S09": edges})
    return f, wflags, wg
