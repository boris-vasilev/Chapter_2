#!/usr/bin/env python
"""Rebuild the hub-removal overlap analysis (fig_h1_overlap) in order:

  ov_00_checks.py        Step 0 checks (stops on failure)
  ov_01_overlap.py       Step 1 numbers (1a-1c)
  ov_02_pseudo_sets.py   pseudo-anchor gene sets (skips existing runs) + check
  ov_03_recovery.py      Step 2 numbers + checks
  ov_fig_h1_overlap.py   figures/hub_exclusion/fig_h1_overlap.{pdf,png}

    cd vis/hub_exclusion && uv run ov_build.py
"""

import subprocess
import sys

from ov_common import HERE

STEPS = ["ov_00_checks.py", "ov_01_overlap.py", "ov_02_pseudo_sets.py",
         "ov_03_recovery.py", "ov_fig_h1_overlap.py"]

if __name__ == "__main__":
    for s in STEPS:
        print(f"== {s}", flush=True)
        subprocess.run([sys.executable, str(HERE / s)], check=True, cwd=HERE)
