"""Run the whole pipeline in order: collect -> quality checks -> clean -> analyze
-> tables/figures -> report. Each step is a plain script that can also be run alone.

Run:  python src/run_all.py
"""
import subprocess
import sys
from pathlib import Path

SRC = Path(__file__).resolve().parent
STEPS = ["01_collect.py", "02_quality_checks.py", "03_clean.py",
         "04_analysis.py", "05_tables_figures.py", "06_report.py"]

for step in STEPS:
    print(f"\n===== {step} =====", flush=True)
    result = subprocess.run([sys.executable, str(SRC / step)], cwd=SRC.parent)
    if result.returncode != 0:
        sys.exit(f"{step} failed (exit code {result.returncode})")
print("\nAll steps finished. Outputs are in outputs/.")
