#!/usr/bin/env python3

import subprocess
import sys
from pathlib import Path

here=Path(__file__).resolve().parent
files=[
    "cosmology-solver.py",
    "distance-ladder.py",
    "monte-carlo-sim.py",
    "tension-analysis.py"
]

for f in files:
    print(f"\n--- {f} ---",flush=True)
    subprocess.run([sys.executable,str(here/"src"/f)],check=True)

print(f"\nFigures saved to {here/'plots'}",flush=True)
