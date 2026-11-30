"""Plot the orbit CSV written by orbit_sim.

Usage:  python scripts/plot_orbit.py [path/to/orbit.csv]

With no argument it reads <project>/output/orbit.csv (found relative to this
script, so it works from any folder). Shows four panels:
  1. 3D orbit around the Earth (inertial frame)
  2. Ground track (latitude/longitude)
  3. Altitude over time
  4. RAAN over time (the orbit-plane drift caused by J2)
The figure is also saved as orbit.png next to the CSV.

Needs only matplotlib (python -m pip install matplotlib).
"""
import csv
import sys
from pathlib import Path

try:
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter, MultipleLocator, StrMethodFormatter
    import numpy as np  # installed automatically with matplotlib
except ImportError:
    sys.exit("matplotlib is not installed. Run:  python -m pip install matplotlib")

EARTH_RADIUS_KM = 6378.137

# ---- Load the CSV -----------------------------------------------------------------
project_dir = Path(__file__).resolve().parent.parent
csv_path = Path(sys.argv[1]) if len(sys.argv) > 1 else project_dir / "output" / "orbit.csv"
if not csv_path.exists():
    sys.exit(f"CSV not found: {csv_path}\nRun orbit_sim first (it prints where it wrote the file).")

meta = {}         # "# key: value" lines at the top of the file
data_lines = []
with open(csv_path, newline="") as f:
    for line in f:
        if line.startswith("#"):
            key, _, value = line[1:].partition(":")
            meta[key.strip()] = value.strip()
        else:
            data_lines.append(line)

rows = list(csv.DictReader(data_lines))
if not rows:
    sys.exit(f"CSV has no data rows: {csv_path}")
col = {key: [float(r[key]) for r in rows] for key in rows[0]}
t_hours = [t / 3600.0 for t in col["t_s"]]
epoch = meta.get("epoch")
time_label = f"Time since {epoch}" if epoch else "Time since epoch"
hour_fmt = StrMethodFormatter("{x:g}h")  # tick labels like "0h, 10h"

# ---- Figure -------------------------------------------------------------------------
fig = plt.figure(figsize=(14, 9))
fig.suptitle(f"{meta.get('name', 'Satellite')}   |   epoch {meta.get('epoch', '?')}   |   {meta.get('model', '')}", fontsize=16)

# 1. 3D orbit with a wireframe Earth.
ax3d = fig.add_subplot(2, 2, 1, projection="3d")
u, v = np.meshgrid(np.linspace(0, 2 * np.pi, 25), np.linspace(0, np.pi, 13))
ax3d.plot_wireframe(EARTH_RADIUS_KM * np.cos(u) * np.sin(v), EARTH_RADIUS_KM * np.sin(u) * np.sin(v),
                    EARTH_RADIUS_KM * np.cos(v), color="tab:blue", alpha=0.5, linewidth=0.5)
ax3d.plot(col["x_km"], col["y_km"], col["z_km"], color="tab:red", linewidth=0.8)
ax3d.scatter([col["x_km"][0]], [col["y_km"][0]], [col["z_km"][0]], color="black", s=15, label="start")
ax3d.scatter([col["x_km"][-1]], [col["y_km"][-1]], [col["z_km"][-1]], color="black", marker="x",s=20, label="end")
lim = max(max(abs(v) for v in col[k]) for k in ("x_km", "y_km", "z_km"))
ax3d.set_xlim(-lim, lim); ax3d.set_ylim(-lim, lim); ax3d.set_zlim(-lim, lim)
ax3d.set_box_aspect((1, 1, 1))
ax3d.set_xlabel("x [10³ km]"); ax3d.set_ylabel("y [10³ km]"); ax3d.set_zlabel("z [10³ km]")
for axis in (ax3d.xaxis, ax3d.yaxis, ax3d.zaxis):  # ticks every 2000 km, labeled in thousands
    axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v / 1000:g}"))
    axis.set_major_locator(MultipleLocator(2000))
ax3d.set_title("Orbit (TEME inertial frame)")
ax3d.legend(loc="upper left")
raan = col["raan_deg"][0]        # declares the initial RAAN for viewing
azim = np.degrees(raan) - 90.0   # azimuth of the orbit normal h
elev = 25.0
ax3d.view_init(elev=elev, azim=azim)

# 2. Ground track. Insert a break where longitude wraps from +180 to -180,
#    so matplotlib doesn't draw a line across the whole map.
# Coastlines come from cartopy (python -m pip install cartopy); without it the
# track is drawn on a plain lat/lon grid as before.
try:
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
except ImportError:
    ccrs = None
if ccrs:
    ax_gt = fig.add_subplot(2, 2, 2, projection=ccrs.PlateCarree())
    ax_gt.coastlines(linewidth=0.5, color="tab:blue", alpha=0.7)
    ax_gt.add_feature(cfeature.BORDERS, linewidth=0.3, edgecolor="tab:blue", alpha=0.4)
    ax_gt.set_global()
    ax_gt.set_xticks(range(-180, 181, 60), crs=ccrs.PlateCarree())
    ax_gt.set_yticks(range(-90, 91, 30), crs=ccrs.PlateCarree())
    ax_gt.gridlines(xlocs=range(-180, 181, 30), ylocs=range(-90, 91, 30),
                    color="gray", alpha=0.3, linewidth=0.5)
else:
    ax_gt = fig.add_subplot(2, 2, 2)
    ax_gt.set_xlim(-180, 180); ax_gt.set_ylim(-90, 90)
    ax_gt.set_xticks(range(-180, 181, 60)); ax_gt.set_yticks(range(-90, 91, 30))
    ax_gt.set_aspect("equal")
    ax_gt.grid(True, alpha=0.3)
lon_plot, lat_plot = [], []
for i, (lon, lat) in enumerate(zip(col["lon_deg"], col["lat_deg"])):
    if i > 0 and abs(lon - col["lon_deg"][i - 1]) > 180:
        lon_plot.append(float("nan")); lat_plot.append(float("nan"))
    lon_plot.append(lon); lat_plot.append(lat)
ax_gt.plot(lon_plot, lat_plot, color="tab:red", linewidth=0.8)
ax_gt.plot(col["lon_deg"][0], col["lat_deg"][0], "ko", markersize=4, label="start")
ax_gt.plot(col["lon_deg"][-1], col["lat_deg"][-1], "kx", markersize=6, label="end")
ax_gt.set_xlabel("Longitude [deg]"); ax_gt.set_ylabel("Latitude [deg]")
ax_gt.set_title("Ground track")
ax_gt.legend(loc="lower left")

# 3. Altitude above the WGS-84 ellipsoid.
ax_alt = fig.add_subplot(2, 2, 3)
ax_alt.plot(t_hours, col["alt_km"], "k")
ax_alt.set_xlabel(time_label); ax_alt.set_ylabel("Altitude [km]")
ax_alt.xaxis.set_major_formatter(hour_fmt)
ax_alt.set_title("Altitude")
ax_alt.grid(True, alpha=0.3)

# 4. RAAN (unwrapped so it doesn't jump at 0/360 deg).
raan = col["raan_deg"][:]
for i in range(1, len(raan)):
    while raan[i] - raan[i - 1] > 180: raan[i] -= 360
    while raan[i] - raan[i - 1] < -180: raan[i] += 360
ax_raan = fig.add_subplot(2, 2, 4)
ax_raan.plot(t_hours, raan, "k")
ax_raan.set_xlabel(time_label); ax_raan.set_ylabel("RAAN [deg]")
ax_raan.xaxis.set_major_formatter(hour_fmt)
ax_raan.set_title("Orbit-plane drift (RAAN)")
ax_raan.grid(True, alpha=0.3)

fig.tight_layout()

# Always save a PNG, so there is a result even if no window can open.
png_path = csv_path.with_suffix(".png")
fig.savefig(png_path, dpi=120)
print(f"Saved plot to {png_path}")
plt.show()
