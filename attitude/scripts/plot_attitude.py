"""Plot the CSV written by attitude_demo.

Usage:  python attitude/scripts/plot_attitude.py [path/to/attitude_output.csv]

With no argument it reads <project>/output/attitude_output.csv (found relative to
this script, so it works from any folder). The figure is saved as a PNG next to
the CSV and also shown in a window.

Needs only matplotlib (pip install matplotlib). Plotting is kept in Python so the
C++ code has no dependency on Python or any plotting library.
"""
import csv
import sys
from pathlib import Path

try:
    import matplotlib.pyplot as plt
except ImportError:
    sys.exit("matplotlib is not installed. Run:  python -m pip install matplotlib")

# Default CSV location: <project>/output/attitude_output.csv
project_dir = Path(__file__).resolve().parent.parent.parent  # <project>/attitude/scripts -> <project>
csv_path = Path(sys.argv[1]) if len(sys.argv) > 1 else project_dir / "output" / "attitude_output.csv"

if not csv_path.exists():
    sys.exit(f"CSV not found: {csv_path}\nRun attitude_demo first (it prints where it wrote the file).")

# Read every column into a list of floats, keyed by the header name.
with open(csv_path, newline="") as f:
    rows = list(csv.DictReader(f))
if not rows:
    sys.exit(f"CSV is empty: {csv_path}")
data = {key: [float(r[key]) for r in rows] for key in rows[0]}
t = data["t_s"]

fig, ax = plt.subplots(4, 1, sharex=True, figsize=(9, 10))

# Pointing error on a log scale (skip zeros, which log scale can't show).
err_t = [ti for ti, e in zip(t, data["error_deg"]) if e > 0]
err = [e for e in data["error_deg"] if e > 0]
ax[0].plot(err_t, err)
ax[0].set_ylabel("Pointing error [deg]")
ax[0].set_yscale("log")

for axis in "xyz":
    ax[1].plot(t, data[f"w{axis}_dps"], label=axis)
    ax[2].plot(t, data[f"wheel_{axis}_rpm"], label=axis)
    ax[3].plot(t, data[f"u_{axis}_Nm"], label=axis)
ax[1].set_ylabel("Body rate [deg/s]")
ax[2].set_ylabel("Wheel speed [rpm]")
ax[3].set_ylabel("Wheel torque [N m]")
ax[3].set_xlabel("Time [s]")

for a in ax:
    a.grid(True, alpha=0.3)
for a in ax[1:]:
    a.legend(loc="upper right")
fig.tight_layout()

# Always save a PNG, so there is a result even if no plot window can open.
png_path = csv_path.with_suffix(".png")
fig.savefig(png_path, dpi=120)
print(f"Saved plot to {png_path}")

plt.show()
