"""Run the portable comparisons from any directory, with no network access."""

import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
JOBS = [
    ["verify_provenance.py"],
    ["verify_examples.py"],
    ["verify_exact_split.py"],
    ["benchmark_split.py", "--check"],
    ["verify_layers.py"],
    ["verify_chords.py"],
    ["verify_transition.py"],
    ["window_errors.py"],
    ["report_tables.py"],
    ["verify_ensemble.py"],
    ["verify_saved_certificate.py"],
    ["verify_e8_supplements.py"],
    ["run_all.py"],
]

def check_timing_metadata(path):
    """The table divides process CPU nanoseconds per block by calls and by 1,000."""
    report = json.loads(Path(path).read_text(encoding="utf-8"))
    for key, expected in (("clock", "process_time_ns"), ("unit", "ns per block")):
        if report.get(key) != expected:
            raise ValueError(f"{path}: expected {key}={expected!r}, got {report.get(key)!r}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python without -O.")
    check_timing_metadata(HERE / "split_timings.json")
    print("Verified process_time_ns and ns per block for the recorded split timings.")
    for cmd in JOBS:
        print("\nRunning", *cmd, flush=True)
        subprocess.run(
            [sys.executable, "-B", *cmd],
            env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"),
            cwd=HERE,
            check=True,
        )
    print(f"All {len(JOBS)} portable verification commands passed.")
