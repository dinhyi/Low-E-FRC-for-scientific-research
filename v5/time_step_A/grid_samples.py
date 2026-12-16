"""Run from cluster project root. Print A metrics by physical time without modifying the parent."""
import csv
from dataclasses import replace
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path.cwd() / "v5"))
from grid_report import measure, v4

folder = Path(sys.argv[1])
cfg = json.loads((folder/"parameters.json").read_text())
assert cfg["dt_s"] == 5.e-10 and cfg["steps"] == 3200 and cfg["snapshot_steps"] == [0,2800,3200]
trial = replace(v4.TRIAL, name="hill160", cells=160, dt_ns=.5, sub=8, duration_ns=1600)
for i, row in enumerate(measure(trial, [0,1400,1600],folder)):
    if i == 0:
        writer = csv.DictWriter(sys.stdout,list(row),lineterminator="\n")
        writer.writeheader()
    writer.writerow(row)
