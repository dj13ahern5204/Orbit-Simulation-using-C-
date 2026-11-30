"""Compare altitude and RAAN drift: SatSim vs GMAT.

Plots
  1. altitude of both runs and their difference
  2. RAAN of both runs and the difference in RAAN *drift* (initial offset
     removed, so a constant frame offset TEME vs MJ2000 doesn't hide it)

Usage:
    python scripts/GMAT_Comparison.py [satsim.csv] [gmat.txt] [--out diff.png]

Defaults: output/orbit.csv, GMAT/OrbitSim_GMAT_Report.csv,
output/satsim_vs_gmat.png.
"""
import argparse
import re
from datetime import datetime
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter
import numpy as np
import pandas as pd

# ---- column names ------------------------------------------------------------
SATSIM_TIME, SATSIM_ALT, SATSIM_RAAN = "t_s", "alt_km", "raan_deg"

GMAT_TIME = "ISS.UTCGregorian"          # or a numeric one, e.g. ISS.ElapsedSecs
GMAT_ALT = "ISS.Earth.Altitude"
GMAT_RAAN = "ISS.EarthMJ2000Eq.RAAN"

# Default file locations, found from this script's location (<repo>/scripts/),
# so it works no matter which folder you run it from.
REPO = Path(__file__).resolve().parent.parent
DEFAULT_SATSIM = REPO / "output" / "orbit.csv"
DEFAULT_GMAT = REPO / "GMAT" / "OrbitSim_GMAT_Report.csv"
DEFAULT_OUT = REPO / "output" / "satsim_vs_gmat.png"
# -----------------------------------------------------------------------------

# GMAT UTCGregorian, e.g. "28 Nov 2026 12:34:56.789" (contains spaces).
GREG_RE = re.compile(r"(\d{1,2}) ([A-Za-z]{3}) (\d{4}) (\d{2}:\d{2}:\d{2}\.\d+)")


def require(df, cols, path):
    missing = [c for c in cols if c not in df.columns]
    if missing:
        raise SystemExit(f"{path}: missing columns {missing}\n"
                         f"available: {list(df.columns)}")


def load_satsim(path):
    """Return t [s], alt [km], raan [deg], epoch (from '# epoch:' or None)."""
    with open(path) as f:
        lines = f.readlines()
    epoch = None
    for ln in lines:
        if ln.startswith("# epoch:"):
            epoch = datetime.strptime(ln.split(":", 1)[1].strip(),
                                      "%Y-%m-%d %H:%M:%S.%f UTC")
    skip = next((i for i, ln in enumerate(lines) if len(ln.split(",")) >= 3),
                None)
    if skip is None:
        raise SystemExit(f"{path}: no comma-separated header found")
    df = pd.read_csv(path, skiprows=skip, skipinitialspace=True)
    df.columns = df.columns.str.strip()
    require(df, [SATSIM_TIME, SATSIM_ALT, SATSIM_RAAN], path)
    df = df.sort_values(SATSIM_TIME)
    return (df[SATSIM_TIME].to_numpy(float), df[SATSIM_ALT].to_numpy(float),
            df[SATSIM_RAAN].to_numpy(float), epoch)


def load_gmat(path, t0=None):
    """Return t [s], alt [km], raan [deg], first epoch.

    t is measured from t0 (SatSim's epoch) when given, else from the first row.
    """
    with open(path) as f:
        lines = [ln for ln in f if ln.strip()]
    header = lines[0].split()
    rows = [GREG_RE.sub(lambda m: "_".join(m.groups()), ln).split()
            for ln in lines[1:]]
    if len(rows[0]) != len(header):
        raise SystemExit(
            f"{path}: header has {len(header)} names but data rows have "
            f"{len(rows[0])} fields.\nheader: {header}\nrow 1:  {rows[0]}")
    df = pd.DataFrame(rows, columns=header)
    require(df, [GMAT_TIME, GMAT_ALT, GMAT_RAAN], path)

    try:  # numeric time column
        t = df[GMAT_TIME].astype(float).to_numpy()
        epoch0 = None
    except ValueError:  # UTCGregorian
        epochs = [datetime.strptime(s, "%d_%b_%Y_%H:%M:%S.%f")
                  for s in df[GMAT_TIME]]
        epoch0 = epochs[0]
        ref = t0 or epoch0
        t = np.array([(e - ref).total_seconds() for e in epochs])
    alt = df[GMAT_ALT].astype(float).to_numpy()
    raan = df[GMAT_RAAN].astype(float).to_numpy()
    _, idx = np.unique(t, return_index=True)  # drop repeated epochs
    return t[idx], alt[idx], raan[idx], epoch0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("satsim", nargs="?", default=str(DEFAULT_SATSIM))
    ap.add_argument("gmat", nargs="?", default=str(DEFAULT_GMAT))
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    a = ap.parse_args()
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)

    t_s, alt_s, raan_s, epoch_s = load_satsim(a.satsim)
    t_g, alt_g, raan_g, epoch_g = load_gmat(a.gmat, epoch_s)
    if epoch_s and epoch_g and abs((epoch_g - epoch_s).total_seconds()) > 1e-3:
        print(f"WARNING: GMAT starts at {epoch_g} UTC but SatSim epoch is "
              f"{epoch_s} UTC ({(epoch_g - epoch_s).total_seconds():+.3f} s). "
              "Check ISS.DateFormat in the GMAT script (should be UTCGregorian).")
    epoch0 = epoch_s or epoch_g

    # Compare on SatSim's times inside GMAT's span. Unwrap RAAN so 0/360
    # crossings don't show up as jumps.
    keep = (t_s >= t_g[0]) & (t_s <= t_g[-1])
    t = t_s[keep]
    if not np.all(np.isin(t, t_g)):
        print("note: time grids differ, GMAT values are linearly interpolated")
    alt_ref = np.interp(t, t_g, alt_g)
    raan_ref = np.interp(t, t_g, np.unwrap(raan_g, period=360.0))
    raan_sim = np.unwrap(raan_s[keep], period=360.0)
    alt_sim = alt_s[keep]

    e_alt = (alt_sim - alt_ref)                         # km
    e_raan = raan_sim - raan_ref                        # deg
    e_raan = (e_raan + 180.0) % 360.0 - 180.0
    drift = e_raan - e_raan[0]                           # deg

    th = t / 3600.0
    fig, ax = plt.subplots(2, 2, figsize=(12, 7), sharex=True)
    ax[0, 0].plot(th, alt_sim,"k", label="SatSim")
    ax[0, 0].plot(th, alt_ref, "r--", label="GMAT")
    ax[0, 0].set_ylabel("Altitude [km]")
    ax[0, 0].legend()
    ax[1, 0].plot(th, e_alt, "k")
    ax[1, 0].set_ylabel("Altitude Error [km]")

    ax[0, 1].plot(th, raan_sim - raan_sim[0],"k", label="SatSim")
    ax[0, 1].plot(th, raan_ref - raan_ref[0], "r--", label="GMAT")
    ax[0, 1].set_ylabel("RAAN − RAAN₀ [deg]")
    ax[0, 1].legend()
    ax[1, 1].plot(th, drift * 1e3, "k")
    ax[1, 1].set_ylabel("RAAN Drift Error [10⁻³ deg]")

    xl = (f"Time since {epoch0:%Y-%m-%d %H:%M:%S.%f}"[:-3] + " UTC" if epoch0
          else "Time since epoch")
    for x in ax.flat:
        x.grid(alpha=0.3)
    for x in ax[1]:
        x.set_xlabel(xl)
        x.xaxis.set_major_formatter(StrMethodFormatter("{x:g}h"))
    fig.suptitle("SatSim vs. GMAT Comparison", fontsize=16)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    print(f"saved plot to {out.resolve()}")

    days = (t[-1] - t[0]) / 86400.0
    rate_s = (raan_sim[-1] - raan_sim[0]) / days
    rate_g = (raan_ref[-1] - raan_ref[0]) / days
    print(f"initial RAAN offset  = {e_raan[0]:.4f} deg (frame/initial state)")
    print(f"RAAN rate SatSim     = {rate_s:.5f} deg/day")
    print(f"RAAN rate GMAT       = {rate_g:.5f} deg/day")
    print(f"final RAAN drift err = {drift[-1]:.2f} deg")
    print(f"altitude err  mean = {e_alt.mean():.1f} m, "
          f"max |.| = {np.abs(e_alt).max():.1f} m")
    plt.show()


if __name__ == "__main__":
    main()