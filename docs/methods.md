# Methods

*Exploratory, educational analysis. Every number below is produced by the scripts in `src/` and collected in `outputs/key_numbers.json`.*

## Data source and license

We used the VitalDB open dataset. It contains intraoperative vital-sign recordings and case-level clinical information for 6,388 non-cardiac surgical cases from one academic hospital in Seoul, Korea (Lee et al., *Sci Data* 2022;9:279, doi:10.1038/s41597-022-01411-5).

The dataset is released under a Creative Commons Attribution 4.0 International (CC BY 4.0) license. The data-use terms prohibit any attempt to re-identify patients. No such attempt was made, and the analysis uses only the de-identified fields provided.

We accessed the data through the VitalDB open web API (`api.vitaldb.net`) on 4–5 December 2026 (download date in `data/raw/download_metadata.json`). We used three things from the API:
- the clinical table (`/cases`);
- the track list (`/trks`);
- five monitor tracks recorded by the Solar 8000 patient monitor:

| Track | What it measures |
|---|---|
| `ART_MBP` | arterial mean pressure |
| `ART_SBP` | arterial systolic pressure |
| `ART_DBP` | arterial diastolic pressure |
| `NIBP_MBP` | non-invasive (cuff) mean pressure |
| `HR` | heart rate |

## Cohort selection

Inclusion criteria were applied in this order:
1. Age ≥ 18 years.
2. General anesthesia (`ane_type` = "General").
3. Presence of an `ART_MBP` track.

Of 6,388 cases, 3,654 were eligible. We drew a random sample of 400 cases (pandas `sample`, seed 42) to keep download and runtime manageable (Figure 1). Cases were not excluded for data-quality reasons at this stage.

## Signal processing

These monitor tracks are recorded about every 2 seconds (median sampling interval in the source files). Each case's tracks were aligned on a fixed 2-second grid, with each sample placed in the bin containing its timestamp. Empty bins were left missing and were not interpolated.

The original files are kept unchanged in `data/raw/tracks/`, so every correction can be traced back to the source value.

## Data-quality rules

We defined 23 documented rules (field edits). Each has an ID, threshold, rationale and likely root cause; full details are in `docs/data_quality_rules.md`.

**Twelve case-level rules (C01–C12)** check the clinical table:
- missing or out-of-range demographics;
- BMI inconsistent with height and weight;
- missing or unexpected ASA class;
- end times not after start times;
- an operation that falls outside the anesthesia window;
- implausible durations.

These rules were applied to all 6,331 adult cases and to the 400-case cohort.

**Eleven signal-level rules (S01–S11)** were applied to the cohort:

| Rule | What it flags |
|---|---|
| S01 | Arterial MAP < 20 mmHg |
| S02 | Arterial MAP > 200 mmHg |
| S03 | Impossible cuff (NIBP) MAP |
| S04 | Impossible heart rate (≤ 0 or > 250 bpm) |
| S05 | Arterial MAP identical for ≥ 60 s (flatline) |
| S06 | Arterial MAP change > 40 mmHg within 2 s (spike) |
| S07 | Heart-rate change > 40 bpm within 2 s (spike) |
| S08 | Arterial gaps ≥ 60 s between the first and last recorded arterial reading |
| S09 | Arterial gaps ≥ 60 s at the start or end of anesthesia |
| S10 | Arterial readings outside the anesthesia window |
| S11 | Non-pulsatile arterial pressure: pulse pressure (systolic − diastolic) < 5 mmHg |

Each flag was assigned one likely root cause:
- sensor or line artifact;
- data-entry or input error;
- missing data;
- out-of-window recording.

The assignment is based on the pattern of values. It is not verified against clinical records.

**Two thresholds were revised after examining their results** (both revisions are documented with their evidence):

- **S01 lower bound, raised from 0 to 20 mmHg.** Cleaned traces still contained near-zero readings while the heart rate was normal. The choice was tested with a sensitivity analysis (`sensitivity_map_lower_bound.csv`). Under the original rules (≤ 0 bound, no S11), hypotension incidence was 91.8%, against 77.2% with both revisions.
- **S11 added.** A before/after plot showed a segment of plausible-looking MAP with a pulse pressure of 0 mmHg. The 5 mmHg threshold sits at a trough in the pulse-pressure distribution.

The flatline threshold was also checked at 30, 60, 120 and 300 s (`flatline_sensitivity.csv`).

## Cleaning

| Problem | Action |
|---|---|
| Arterial artifacts (S01, S02, S05, S06, S11) | Set to missing |
| Readings within 4 s of an S01 or S02 value | Set to missing (buffer) |
| Heart-rate artifacts (S04, S07) | Set to missing |
| Gaps (S08, S09) | Left missing; not imputed |
| Out-of-window readings (S10) | Kept in the raw data; excluded from intraoperative metrics |
| ASA VI | Set to missing; original value kept |
| One case with an unusable anesthesia end time | End time replaced by the recording end time |

Every change is logged by rule, case and count (`cleaning_log_signals.csv`, `cleaning_log_cases.csv`). In total, 197,211 arterial values were removed.

No case was dropped silently. Cases with valid arterial MAP for less than 50% of the anesthesia window (n = 23) were flagged with a stated reason and excluded from the analysis. All 23 had no valid arterial MAP in the window at all.

*Note:* gap counts in the cleaning log differ slightly from the Phase 2 summary. One case's anesthesia window was corrected before cleaning, which changed the window the gap rules measured.

## Variable definitions

The full data dictionary, with units, sources, allowed ranges and missingness, is in `docs/data_dictionary.md`.

**Intraoperative hypotension** was defined as cleaned arterial MAP < 65 mmHg for a cumulative ≥ 1 min within the anesthesia window. The absolute 65 mmHg threshold and the cumulative-minutes exposure follow Salmasi et al. (*Anesthesiology* 2017;126:47–65). That study examined cumulative exposures of 1, 3, 5 and 10 min below absolute thresholds.

Related variables:
- **Minutes below 65 mmHg:** the number of 2-s samples below 65 mmHg, multiplied by 2 s.
- **Percentage of time below 65 mmHg:** minutes below 65 mmHg divided by the minutes of valid arterial monitoring.
- **Early intraoperative MAP:** the median cleaned MAP over the first 5 minutes of valid arterial monitoring. We did not use a pre-induction baseline because pre-anesthesia readings were available for few cases.

## Statistical methods

**Descriptive statistics:**
- Continuous variables are reported as median (IQR) and compared between groups with the Mann–Whitney U test.
- Categorical variables are reported as n (%) and compared with the χ² test, or Fisher's exact test for 2×2 tables with any expected count < 5. Tables with expected counts < 5 are flagged as approximate.
- Associations among numeric variables were summarised with Spearman correlations.

**Regression:** a multivariable logistic regression (statsmodels 0.15) related hypotension to seven predictors:
- age (per 10 y);
- sex;
- BMI (per 5 kg/m²);
- ASA class ≥ 3;
- emergency surgery;
- preoperative hypertension;
- anesthesia duration (per 60 min).

Predictors were chosen before fitting. They are routinely recorded case characteristics, and the model was limited to about one predictor per 10 events in the smaller outcome group. With 85 non-events and 7 predictors, that gives about 12 events per variable; the smaller class is the limiting count. Early MAP was excluded because it is measured inside the outcome window.

The analysis was complete-case: 14 cases were missing ASA class, leaving n = 363 (278 with hypotension, 85 without). Collinearity was assessed with variance inflation factors (maximum 1.21). Results are odds ratios with 95% Wald confidence intervals, McFadden pseudo-R² and apparent AUC (no held-out validation).

**Sensitivity analysis:** the same model was refitted with ≥ 5-min and ≥ 10-min definitions of hypotension.

All analyses used Python 3.13 with the package versions pinned in `requirements.txt`.

## Limitations

- **Single centre, one population.** The data come from one hospital in Korea, which limits generalisability.
- **Small exploratory sample.** 363 cases entered the model, so confidence intervals are wide and only large associations can be detected.
- **Rule-based artifact detection.**
  - Thresholds are working rules chosen from the data's distribution and physiology, not validated cut-offs.
  - Root causes are inferred from value patterns, not confirmed against clinical records.
  - S11 cannot evaluate samples with missing systolic or diastolic pressure; 0.14% of cleaned in-window MAP values remain below 40 mmHg.
- **Duration is partly built into the outcome.** A cumulative-time outcome mechanically favours longer cases.
- **No adjustment for intraoperative treatment.** Vasopressors and anesthetic depth were not modelled. The associations are not causal and should not inform clinical decisions.
- **Incomplete coverage for some cases.** The arterial line is often placed after induction, so post-induction hypotension before line placement is not captured.

## References

1. Lee HC, Park Y, Yoon SB, Yang SM, Park D, Jung CW. VitalDB, a high-fidelity multi-parameter vital signs database in surgical patients. *Sci Data*. 2022;9(1):279. doi:10.1038/s41597-022-01411-5
2. Salmasi V, Maheshwari K, Yang D, Mascha EJ, Singh A, Sessler DI, Kurz A. Relationship between intraoperative hypotension, defined by either reduction from baseline or absolute thresholds, and acute kidney and myocardial injury after noncardiac surgery: a retrospective cohort analysis. *Anesthesiology*. 2017;126(1):47–65. doi:10.1097/ALN.0000000000001432
