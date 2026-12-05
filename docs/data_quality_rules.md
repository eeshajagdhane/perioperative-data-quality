# Data-quality rules (field edits)

Rules are implemented in [`src/quality_rules.py`](../src/quality_rules.py) and counted by
[`src/02_quality_checks.py`](../src/02_quality_checks.py). Every count quoted below comes from
`outputs/tables/data_quality_summary.csv` and `outputs/tables/data_quality_root_causes.csv`;
rerun the script to regenerate them.

**Populations.** Case-level rules run on all adult cases in the VitalDB clinical table
(n = 6,331) and on the 400-case study cohort. Signal-level rules run on the cohort, the only
cases whose tracks were downloaded. Signals are checked on the 2-second grid built in Phase 1.

**Time reference.** VitalDB stores times in seconds from the start of the recording
(`casestart` = 0). The *anesthesia window* is `anestart` to `aneend`.

## Root-cause categories

| Root cause | Reasoning | Suggested solution |
|---|---|---|
| **Sensor or line artifact** | These values are not physically plausible as sustained readings: MAP < 20, HR > 250, a value frozen for minutes, or a 40 mmHg jump in 2 s. They most likely come from the measuring system, for example an arterial line that is open to air, being zeroed, flushed or clamped, or ECG noise from electrocautery. | Add a validation check at data ingestion that flags impossible, flat or spiking arterial values before the data are used for analysis. |
| **Data-entry or input error** | People type or chart these fields. An impossible value or an end time before a start time is most likely a keying or charting error, not a measurement. | Add hard validation ranges and start-before-end checks to the entry form so these values cannot be saved. |
| **Missing data** | The value was never recorded. Either a field was left blank, or the monitor shows no samples (line not yet placed, disconnected, or removed). | Make key fields mandatory at entry. Report monitoring gaps so disconnections are documented. |
| **Out-of-window recording** | The readings may be real, but they were taken before induction or after emergence, so they do not describe the intraoperative period. | Store the anesthesia start and end markers with the signal, and limit intraoperative metrics to that window automatically. |

## Case-level rules

| ID | Description | Threshold | Root cause | Why this threshold |
|---|---|---|---|---|
| C01 | Missing age, height, weight or BMI | any blank | Missing data | These are needed to describe the patient and to adjust models. |
| C02 | Age outside adult range | < 18 or > 100 y | Input error | The cohort is adults, and > 100 y is implausible in a surgical series. |
| C03 | Height out of range | < 120 or > 220 cm | Input error | These are wide adult bounds that only catch impossible entries, such as cm typed as m. |
| C04 | Weight out of range | < 30 or > 250 kg | Input error | These are wide adult bounds. A value just outside them is flagged for verification, not assumed wrong. |
| C05 | BMI implausible or inconsistent | < 12 or > 70, or differs from weight/height² by > 1 kg/m² | Input error | BMI is derived from height and weight. A mismatch means one of the three was edited by hand. |
| C06 | Missing ASA class | blank | Missing data | ASA class is a standard risk descriptor and a likely model covariate. |
| C07 | ASA class outside 1–5 | not in {1,…,5} | Input error (verify) | ASA VI (brain-dead organ donor) is a valid code but unexpected in routine surgery, so it needs verification. |
| C08 | Anesthesia end missing or not after start | `aneend` blank or ≤ `anestart` | Input error | Time cannot run backwards. |
| C09 | Operation end not after start | `opend` ≤ `opstart` | Input error | Time cannot run backwards. |
| C10 | Operation outside anesthesia window | `opstart` < `anestart` or `opend` > `aneend` | Input error | Surgery should start after and end before anesthesia. |
| C11 | Anesthesia longer than 24 h | `aneend − anestart` > 24 h | Input error | Longer than any plausible single anesthetic in this dataset. |
| C12 | Anesthesia ends long after recording | `aneend` > `caseend` + 1 h | Input error | A few minutes' lag is normal, but an hour or more means the end time is wrong. |

### What the case-level rules found (all adults, n = 6,331)

- **C06, missing ASA (132 cases):** the most common case-level problem.
- **C10, operation outside the anesthesia window (52 cases):**
  - In every flagged case the operation *ends* after anesthesia ends. None starts before anesthesia.
  - The median overshoot is 5 minutes. That fits end times being charted in the wrong order or in rounded increments. It is a hypothesis to raise with the people who chart, not a proven cause.
- **C07, ASA VI (13 cases):** 9 of the 13 belong to **one subject (`subjectid` 3131)** who had nine separate operations. A brain-dead donor would not have repeated scheduled operations, so the code was most likely carried forward from an earlier record.
  - Suggested fix: check ASA VI against the procedure type at entry.
- **C08 and C11, one bad anesthesia end time each:**
  - Case 4476 has `aneend` ≈ −3.7 × 10⁹ s, which looks like a corrupted or default timestamp.
  - Case 4959 has `aneend` ≈ 30.8 h after recording start, while the recording ends at ≈ 6.7 h.
- **C04 and C05, weight and BMI (4 and 2 cases):** adults weighing 24–31 kg with a BMI of 11–12. These may be real (severe cachexia), so they are flagged for verification, not deleted.
- **C01–C03 and C09:** no flags.

In the 400-case cohort the case-level fields are nearly clean:
- 13 cases are missing ASA.
- C07, C10 and C11 each flag 1 case, and C12 flags 2.
- In this dataset, most data-quality problems are in the signals, not the case record.

## Signal-level rules (cohort, n = 400)

| ID | Description | Threshold | Root cause | Why this threshold |
|---|---|---|---|---|
| S01 | Arterial MAP below 20 mmHg | MAP < 20 mmHg | Line artifact | A value at or near zero while the heart rate is normal is the transducer reading atmosphere (zeroing, open stopcock, line not yet connected), not the patient. The first version of this rule used MAP ≤ 0. Phase 3 showed that many near-zero readings above 0 got through, so the bound was raised (see *Revision* below). |
| S02 | Arterial MAP > 200 | MAP > 200 mmHg | Line artifact | Above any sustained physiological MAP. This is the pattern of a line flush or the pressure bag. |
| S03 | Cuff MAP impossible | ≤ 0 or > 200 mmHg | Sensor artifact | Same bounds as the arterial line. |
| S04 | Heart rate impossible | ≤ 0 or > 250 bpm | Sensor artifact | HR 0 alongside a pressure trace means ECG leads off. HR > 250 is outside adult physiology. |
| S05 | Arterial MAP flatline | identical value ≥ 60 s | Line artifact | A real pressure fluctuates with breathing and the heartbeat. A frozen value suggests a clamped, kinked or disconnected line. |
| S06 | Arterial MAP spike | change > 40 mmHg in 2 s | Line artifact | Circulation cannot shift MAP by 40 mmHg in one 2-s step. Sampling or flushing can. |
| S07 | Heart rate spike | change > 40 bpm in 2 s | Sensor artifact | This is usually ECG noise (electrocautery, movement). Some may be real arrhythmias, which is a limitation. |
| S08 | Arterial MAP gap during monitoring | missing ≥ 60 s between first and last reading | Missing data | The line was in place but recording stopped (disconnection, transport, monitor paused). |
| S09 | Arterial MAP not yet or no longer monitored | missing ≥ 60 s at start or end of anesthesia | Missing data | An arterial line is often placed *after* induction and removed before emergence. This is expected, not a dropout, so it is separate from S08. |
| S10 | Arterial MAP recorded outside anesthesia window | time < `anestart` or > `aneend` | Out-of-window | These readings may be real but are not intraoperative. |
| S11 | Arterial MAP non-pulsatile | pulse pressure (SBP − DBP) < 5 mmHg | Line artifact | A line transducing a beating heart shows a gap between systolic and diastolic pressure. A gap near zero while MAP looks plausible is a flat signal: transducer open to air, clamped line or a severely damped system. Uses the `Solar8000/ART_SBP` and `ART_DBP` tracks. Samples without SBP or DBP are not flagged. |

Notes on design choices:
- **The flatline rule (S05) is applied to the arterial line only.** The cuff (NIBP) value is held and repeated every 2 s until the next cuff inflation, so it is always "flat". Applying the rule would flag every cuff reading.
- **The flatline threshold was checked for sensitivity** (`outputs/tables/flatline_sensitivity.csv`):

  | Threshold | Cases flagged |
  |---|---|
  | 30 s | 305 |
  | 60 s | 68 |
  | 120 s | 9 |
  | 300 s | 1 |

  At 30 s, 305 of 400 cases are flagged, which suggests it catches real stable periods. 60 s was chosen as a conservative working threshold. It is not a validated cut-off.
- **The spike rules compare only valid, consecutive samples.** A jump into or out of an impossible value is already caught by S01, S02 or S04.
- **Overlaps are allowed.** One sample can trigger several rules, for example a −10 mmHg reading before induction triggers S01 and S10. Counts are per rule and are not additive.

### What the signal-level rules found

- **S01, MAP < 20 mmHg:** almost every case, 396/400. These readings are 0, slightly negative or just above zero, the signature of an arterial transducer reading atmosphere.
- **S02, MAP > 200:** 345/400 cases. Consistent with line flushes.
- **S06, MAP spike:** 370/400 cases.
- **S05, flatline ≥ 60 s:** 68/400 cases.
- **S09, line not yet or no longer monitored:** 120 cases, about 3.8% of in-window time.
- **S08, true mid-case gaps:** 79 cases.
- **S10, readings outside the anesthesia window:** 184 cases.
- **S11, non-pulsatile arterial MAP:** 7,396 readings in 313 cases. Pulse pressure below 5 mmHg is only 0.32% of valid in-window readings overall but 2.26% of readings with MAP < 65 mmHg. These artifacts fall disproportionately in the range that defines hypotension.

Exact row and case counts and percentages are in `outputs/tables/data_quality_summary.csv`. Figure: `outputs/figures/fig_dq_flags_by_rule.png`.

## Revision: S01 lower bound (found during Phase 3)

The first S01 rule flagged MAP ≤ 0. Under those original rules, the 25th percentile of early intraoperative MAP after cleaning was 9 mmHg, which cannot be real in an anesthetized patient. Hypotension incidence was 91.8%. Both numbers are reproduced in `outputs/tables/sensitivity_map_lower_bound.csv` (row: bound 0.5, S11 off).

The distribution of raw in-window arterial MAP (`evidence_art_map_bands.csv`) showed the cause:

| MAP band (mmHg) | Readings |
|---|---|
| 0–10 | 24,945 |
| 10–20 | 6,619 |
| 20–30 | 4,236 |
| 30–40 | 3,218 |
| 40–50 | 10,653 |

Readings cluster just above zero, thin out between 20 and 40 mmHg, then rise again. The near-zero cluster is a transducer reading atmosphere, not the patient. The bound was raised to MAP < 20 mmHg.

With S11 applied, the sensitivity table shows how the results depend on the bound:

| S01 bound | Hypotension | Early-MAP 25th percentile |
|---|---|---|
| ≤ 0 mmHg | 83.8% | 57 mmHg |
| < 20 mmHg (chosen) | 77.2% | 69 mmHg |
| < 30 mmHg | 74.8% | 73 mmHg |

## Revision: S11 pulse-pressure rule (found during Phase 5)

The before/after figure for case 2345 showed a stretch at about 22 mmHg that survived cleaning. Within that case's anesthesia window, while raw MAP was 20–40 mmHg (`evidence_example_case_pulse_pressure.csv`):
- the median pulse pressure was 0 mmHg, compared with 51 mmHg when MAP ≥ 65 mmHg;
- the median heart rate was 85 bpm.

So the patient had a pulse, but the line was not transducing it. Range rules cannot detect this, because the value itself is plausible. S11 was added and Phases 2–5 were re-run.

- **Threshold:** among valid in-window readings (`evidence_pulse_pressure_bands.csv`), 6,159 have a pulse pressure ≤ 0 mmHg and only 1,773 fall in 0–5 mmHg. Counts then rise steadily, so 5 mmHg was used.
- **Where the artifacts fall:** pulse pressure < 5 mmHg is 0.32% of valid readings overall but 2.26% of readings with MAP < 65 mmHg (`evidence_rule_revisions.csv`). These artifacts sit disproportionately in the range that defines hypotension.
- **Effect:** hypotension incidence is 81.4% without S11 and 77.2% with it (`sensitivity_map_lower_bound.csv`).
- **Remaining gap:** S11 cannot judge readings where systolic or diastolic pressure is missing. After cleaning, 0.14% of in-window arterial MAP values are still below 40 mmHg.

## Limitations

- **Thresholds are working rules, not validated cut-offs.** They are set wide on purpose, to catch clear errors rather than borderline physiology.
- **Root causes are inferred from the pattern of values.** There is no ground truth, such as nursing notes, to confirm them.
- **The heart-rate spike rule may flag real arrhythmias.**
