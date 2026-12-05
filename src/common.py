"""Shared paths and constants used by every step of the pipeline.

The numbered scripts (01_collect.py, 02_..., ...) cannot be imported as modules
because their names start with digits, so anything reused lives here.
"""
from pathlib import Path

# ---- Paths -----------------------------------------------------------------
ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
RAW_TRACKS = RAW / "tracks"          # one file per (case, track), exactly as served by the API
RAW_GRID = RAW / "grid_2s"           # one file per case, tracks aligned on a 2-second grid
PROCESSED = ROOT / "data" / "processed"
TABLES = ROOT / "outputs" / "tables"
FIGURES = ROOT / "outputs" / "figures"

# ---- VitalDB open API (documented at https://vitaldb.net/docs/) -------------
API = "https://api.vitaldb.net"
CASES_URL = f"{API}/cases"   # case-level clinical information
TRKS_URL = f"{API}/trks"     # track list: caseid, tname, tid

# ---- Track names, confirmed from the /trks list (see 01_collect.py output) --
TRACK_ART_MBP = "Solar8000/ART_MBP"    # invasive (arterial line) mean BP, mmHg
TRACK_NIBP_MBP = "Solar8000/NIBP_MBP"  # non-invasive (cuff) mean BP, mmHg
TRACK_HR = "Solar8000/HR"              # heart rate, beats/min
TRACK_ART_SBP = "Solar8000/ART_SBP"    # invasive systolic BP, mmHg (used for pulse pressure)
TRACK_ART_DBP = "Solar8000/ART_DBP"    # invasive diastolic BP, mmHg (used for pulse pressure)
TRACKS = [TRACK_ART_MBP, TRACK_NIBP_MBP, TRACK_HR, TRACK_ART_SBP, TRACK_ART_DBP]

# Short column names used after download
SHORT = {TRACK_ART_MBP: "art_mbp", TRACK_NIBP_MBP: "nibp_mbp", TRACK_HR: "hr",
         TRACK_ART_SBP: "art_sbp", TRACK_ART_DBP: "art_dbp"}

# ---- Cohort settings --------------------------------------------------------
SEED = 42            # fixed random seed so the sample is reproducible
COHORT_SIZE = 400    # cap to keep download/runtime reasonable
GRID_SECONDS = 2     # Solar8000 numeric tracks are natively recorded every ~2 s


def ensure_dirs():
    for p in [RAW, RAW_TRACKS, RAW_GRID, PROCESSED, TABLES, FIGURES]:
        p.mkdir(parents=True, exist_ok=True)
