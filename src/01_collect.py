"""Phase 1: Collect.

What this script does
1. Downloads the VitalDB case-level clinical table and the track list from the
   open API and saves them unchanged to data/raw/.
2. Prints the real column names and data types, and the track names that match
   arterial mean BP, non-invasive mean BP and heart rate.
3. Builds the cohort step by step and writes a cohort flow table.
4. Downloads three numeric tracks for every cohort case, saves each one exactly
   as served (data/raw/tracks/), then aligns them on a fixed 2-second grid
   (data/raw/grid_2s/). Files already on disk are skipped, so it is re-runnable.

Data: VitalDB open dataset, CC BY 4.0. Cite: Lee HC et al. Sci Data 2022;9:279.
Run:  python src/01_collect.py
"""
import io
import json
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import date

import numpy as np
import pandas as pd
import requests

from common import (CASES_URL, TRKS_URL, API, RAW, RAW_TRACKS, RAW_GRID, TABLES,
                    TRACKS, SHORT, TRACK_ART_MBP, SEED, COHORT_SIZE, GRID_SECONDS,
                    ensure_dirs)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def get_csv(url, retries=3):
    """GET a (gzip-compressed) CSV from the VitalDB API, with simple retries."""
    for attempt in range(retries):
        try:
            r = requests.get(url, timeout=60)
            r.raise_for_status()
            return pd.read_csv(io.BytesIO(r.content))
        except Exception as e:  # network hiccup: wait and try again
            if attempt == retries - 1:
                raise
            print(f"  retry {attempt + 1} for {url}: {e}")
            time.sleep(2 * (attempt + 1))


def load_or_download(url, path):
    """Use the saved raw copy if it exists; otherwise download and save it."""
    if path.exists():
        return pd.read_csv(path)
    df = get_csv(url)
    df.to_csv(path, index=False, compression="gzip")
    return df


# ---------------------------------------------------------------------------
# Step 1-2: clinical table and track list
# ---------------------------------------------------------------------------
def inspect_tables(cases, trks):
    print(f"\nClinical table: {cases.shape[0]} rows x {cases.shape[1]} columns")
    print(cases.dtypes.to_string())

    print(f"\nTrack list: {trks.shape[0]} rows, columns = {list(trks.columns)}")
    counts = trks["tname"].value_counts()
    # Search the real names instead of assuming them
    pattern = r"MBP|SBP|DBP|/HR$|ART"
    print("\nTrack names matching BP / HR (cases with each track):")
    print(counts[counts.index.str.contains(pattern, regex=True)].to_string())
    print("\nTracks used in this project:")
    for t in TRACKS:
        print(f"  {t:22s} present in {counts.get(t, 0)} cases")


# ---------------------------------------------------------------------------
# Step 3: cohort selection with a flow table
# ---------------------------------------------------------------------------
def build_cohort(cases, trks):
    has_art = set(trks.loc[trks["tname"] == TRACK_ART_MBP, "caseid"])

    steps = []
    df = cases.copy()
    steps.append(("All cases in VitalDB open dataset", len(df)))

    df = df[df["age"] >= 18]
    steps.append(("Age >= 18 years", len(df)))

    df = df[df["ane_type"] == "General"]
    steps.append(("General anesthesia (ane_type == 'General')", len(df)))

    df = df[df["caseid"].isin(has_art)]
    steps.append((f"Has arterial BP track ({TRACK_ART_MBP})", len(df)))

    eligible = len(df)
    df = df.sample(n=min(COHORT_SIZE, eligible), random_state=SEED).sort_values("caseid")
    steps.append((f"Random sample (n={COHORT_SIZE}, seed={SEED})", len(df)))

    flow = pd.DataFrame(steps, columns=["step", "n_remaining"])
    flow["n_excluded"] = (-flow["n_remaining"].diff()).fillna(0).astype(int)
    print("\nCohort flow:")
    print(flow.to_string(index=False))
    return df, flow


# ---------------------------------------------------------------------------
# Step 4: track download and 2-second grid
# ---------------------------------------------------------------------------
def download_track(row):
    """Download one (case, track) file unless it is already saved."""
    path = RAW_TRACKS / f"{row.caseid}_{SHORT[row.tname]}.csv.gz"
    if path.exists():
        return "skipped"
    df = get_csv(f"{API}/{row.tid}")
    df.to_csv(path, index=False, compression="gzip")
    return "downloaded"


def build_grid(caseid):
    """Align the case's tracks on a fixed 2-second grid.

    Each native sample is placed in the 2-s bin that contains its timestamp
    (last value wins if two fall in one bin). Bins with no sample stay NaN:
    nothing is interpolated or forward-filled here, because gaps are something
    Phase 2 needs to see.
    """
    out = RAW_GRID / f"{caseid}.csv.gz"
    if out.exists():
        # skip only if the saved grid already has every track column
        if set(SHORT.values()) <= set(pd.read_csv(out, nrows=0).columns):
            return
    series = []
    for tname, short in SHORT.items():
        p = RAW_TRACKS / f"{caseid}_{short}.csv.gz"
        if not p.exists():
            continue  # track absent for this case; it will be all-NaN below
        d = pd.read_csv(p)
        d.columns = ["time", short]  # API columns are Time, <track name>
        d["t"] = (np.floor(d["time"] / GRID_SECONDS) * GRID_SECONDS).astype(int)
        series.append(d.groupby("t")[short].last())
    grid = pd.concat(series, axis=1) if series else pd.DataFrame()
    if len(grid):
        full = np.arange(grid.index.min(), grid.index.max() + GRID_SECONDS, GRID_SECONDS)
        grid = grid.reindex(full)
    grid = grid.reindex(columns=list(SHORT.values()))
    grid.index.name = "time_s"
    grid.to_csv(out, compression="gzip")


def download_tracks(cohort, trks):
    wanted = trks[trks["caseid"].isin(cohort["caseid"]) & trks["tname"].isin(TRACKS)]
    print(f"\nDownloading {len(wanted)} track files for {cohort['caseid'].nunique()} cases ...")
    with ThreadPoolExecutor(max_workers=4) as pool:  # small pool: be polite to the API
        results = list(pool.map(download_track, wanted.itertuples(index=False)))
    print(pd.Series(results).value_counts().to_string())

    # Which tracks each cohort case has (absence is data, not an error)
    avail = (wanted.assign(v=1).pivot_table(index="caseid", columns="tname", values="v",
                                            aggfunc="max", fill_value=0)
             .reindex(cohort["caseid"], fill_value=0)
             .reindex(columns=TRACKS, fill_value=0)
             .rename(columns=SHORT))
    print("\nCohort cases with each track:")
    print(avail.sum().to_string())

    for cid in cohort["caseid"]:
        build_grid(cid)
    return avail


def main():
    ensure_dirs()
    cases = load_or_download(CASES_URL, RAW / "cases.csv.gz")
    trks = load_or_download(TRKS_URL, RAW / "trks.csv.gz")

    inspect_tables(cases, trks)
    cohort, flow = build_cohort(cases, trks)
    avail = download_tracks(cohort, trks)

    flow.to_csv(TABLES / "cohort_flow.csv", index=False)
    cohort[["caseid"]].to_csv(RAW / "cohort_caseids.csv", index=False)
    avail.to_csv(TABLES / "cohort_track_availability.csv")

    meta = {"source": "VitalDB open dataset (https://vitaldb.net)",
            "license": "CC BY 4.0",
            "downloaded_on": str(date.today()),
            "n_cases_table": int(len(cases)), "n_track_rows": int(len(trks)),
            "seed": SEED, "cohort_size": int(len(cohort)), "grid_seconds": GRID_SECONDS}
    (RAW / "download_metadata.json").write_text(json.dumps(meta, indent=2))
    print("\nDone. Grid files in", RAW_GRID)


if __name__ == "__main__":
    main()
