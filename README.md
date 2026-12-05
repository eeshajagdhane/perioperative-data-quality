# Perioperative Data Quality: Finding, Fixing and Analysing Artifact in Surgical Vital-Sign Data

An end-to-end, reproducible research-data project on **open perioperative data** ([VitalDB](https://vitaldb.net), CC BY 4.0):

1. Collect intraoperative blood-pressure data for 400 surgical cases.
2. Write documented data-quality rules.
3. Trace each problem to a likely root cause and suggest a fix.
4. Clean the data with a full audit log.
5. Model which patient and case factors are associated with intraoperative hypotension.
6. Report the results in publication-style tables and figures.

> **Scope.** This is an independent, exploratory and educational analysis of public, de-identified data. It is not affiliated with any institution, involved no patient contact, makes no causal claims and gives no clinical recommendations.

## Reproduce in 3 commands

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python src/run_all.py
```

`run_all.py` runs `src/01_collect.py` through `src/06_report.py` in order:
- The first run downloads about 45 MB from the VitalDB open API (about 58 MB on disk, including the 2-second grids it builds).
- Later runs skip files that are already downloaded.
- Every number in this README comes from `outputs/key_numbers.json` or the CSVs in `outputs/tables/`.

`notebooks/walkthrough.ipynb` walks through each step using the same `src/` code.

## Key results

### 1. Cohort
![Cohort flow](outputs/figures/fig1_cohort_flow.png)

| Step | Cases |
|---|---|
| VitalDB open dataset | 6,388 |
| Eligible (adults, general anesthesia, arterial line track) | 3,654 |
| Random sample (seed 42) | 400 |
| Usable arterial pressure (analysis sample) | 377 |
| Regression, complete cases | 363 |

### 2. Data quality: what was wrong, and why

There are **12 case-level** and **11 signal-level** rules. Each has an ID, a threshold, a rationale and a likely root cause ([rules](docs/data_quality_rules.md)).

![Data-quality flags by rule](outputs/figures/fig2_dq_flags_by_rule.png)

| Root cause | Example finding | Suggested fix |
|---|---|---|
| **Sensor or line artifact** | Transducer reading at or near zero in 396/400 cases; line flushes > 200 mmHg in 345; non-pulsatile pressure in 313 | Validation check at data ingestion that flags flat, zero or spiking arterial values |
| **Data-entry or input error** | 52 adult cases where the operation ends after anesthesia ends; 13 coded ASA VI, 9 of them from one subject with repeated operations | Validation ranges and start-before-end checks at entry |
| **Missing data** | ASA class missing in 132 adult cases; arterial gaps ≥ 60 s during monitoring in 79 cohort cases | Mandatory fields at entry; documented reasons for monitoring gaps |
| **Out-of-window recording** | Arterial readings before induction or after emergence in 184 cases | Store anesthesia markers with the signal; restrict metrics to that window |

**Cleaning:**
- 197,211 arterial values were set to missing and logged by rule and case.
- In a typical case, 7.2% of the in-window recording was removed (median).
- Nothing was dropped silently: 23 cases with no usable arterial pressure are flagged with a stated reason.

![Example case before and after cleaning](outputs/figures/fig5_example_case.png)

**Two rules were revised after checking their own results:**
- **Zero bound raised to 20 mmHg (S01).** Under the original rules, the early-MAP distribution after cleaning was impossible (25th percentile 9 mmHg), which showed near-zero transducer noise was getting through.
- **Pulse-pressure rule added (S11).** The figure above exposed a stretch at about 22 mmHg with a median pulse pressure of 0 mmHg.

Under the original rules, hypotension incidence would have been 91.8% instead of 77.2% (`outputs/tables/sensitivity_map_lower_bound.csv`).

### 3. Hypotension and associated factors (exploratory)

**How common:** 291 of 377 cases (77.2%) had arterial MAP < 65 mmHg for a cumulative ≥ 1 min, a definition following Salmasi et al., 2017. The median was 7.5 min (IQR 1.3–22.4), or 4.4% of monitored time.

![Time with MAP < 65](outputs/figures/fig3_time_map_lt65.png)

**Model:** a multivariable logistic regression (n = 363, 278 events, 85 non-events, max VIF 1.21, AUC 0.774 (apparent, not validated)).
- **Associated with higher odds of hypotension:**
  - Older age: OR 1.47 per 10 years (95% CI 1.21–1.78).
  - Longer anesthesia: OR 1.58 per hour (95% CI 1.30–1.92). This association is partly expected, because a cumulative-time outcome gives longer cases more chances to cross the threshold.
- **Preoperative hypertension:** its CI crossed 1 under the main definition (OR 1.85, 95% CI 0.97–3.54). It excluded 1 only under the stricter definitions: OR 2.07 (1.23–3.48) at ≥ 5 min and OR 2.35 (1.43–3.86) at ≥ 10 min. This is a sensitivity-analysis result, not a main finding.

![Forest plot](outputs/figures/fig4_forest_plot.png)

These are associations in a single-centre exploratory sample, not causal effects. See the [findings](outputs/findings.md) and the limitations section of the [methods](docs/methods.md).

## Skills demonstrated

| Skill | Where |
|---|---|
| **Data collection and cleaning** | API download with cohort flow table and re-runnable caching (`01_collect.py`); rule-based cleaning with a per-case correction log and no silent drops (`03_clean.py`) |
| **Data-quality root-cause analysis** | 23 documented field-edit rules; flags classified into 4 root causes with a suggested fix for each; two rules revised from evidence (`quality_rules.py`, `02_quality_checks.py`, [rules doc](docs/data_quality_rules.md)) |
| **Multivariable statistical modeling** | Logistic regression with missingness and VIF checks, odds ratios with 95% CIs, and outcome-definition sensitivity analysis (`04_analysis.py`) |
| **Publication-ready tables and figures** | Table 1 and Table 2 as CSV, Word-ready HTML and PNG; five journal-style figures as PNG and PDF (`05_tables_figures.py`) |
| **Data documentation** | [Data dictionary](docs/data_dictionary.md) with computed missingness; [methods](docs/methods.md); [one-page summary](outputs/one_pager.pdf) |

## Repository layout

```
src/         numbered pipeline steps, shared rules (quality_rules.py) and paths (common.py)
docs/        data dictionary, data-quality rules, methods
outputs/     tables/, figures/, findings.md, key_numbers.json, one_pager.pdf
data/raw/    downloaded VitalDB files (CC BY 4.0), included as a snapshot; 01_collect.py reuses them or re-downloads if absent
data/processed/  cleaned signals and the case-level analysis table
notebooks/   walkthrough.ipynb
```

## Data source, license and citation

Data are from the **VitalDB open dataset**, licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes made in this project:
- tracks were resampled onto a 2-second grid;
- artifact values were set to missing;
- derived case-level variables were computed.

Please cite:

- Lee HC, Park Y, Yoon SB, Yang SM, Park D, Jung CW. VitalDB, a high-fidelity multi-parameter vital signs database in surgical patients. *Sci Data*. 2022;9:279. doi:10.1038/s41597-022-01411-5

The hypotension definition follows:

- Salmasi V, et al. *Anesthesiology*. 2017;126(1):47–65. doi:10.1097/ALN.0000000000001432
