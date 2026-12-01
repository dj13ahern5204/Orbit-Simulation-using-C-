# Orbit Simulation using C++

C++ orbit propagator. Reads satellites from a TLE file, propagates them with RK4
(two-body + J2 gravity) and plots the orbit in Python. uses standard C++17 and code follows the Google C++ Style Guide (see [STYLE.md](STYLE.md)).

- **Part 1 – Orbit propagation** `include/satsim/`, `src/`, `apps/`, `tests/`, `scripts/`
- **Part 2 – Attitude control**: `attitude/` (in progress, optional build, see below)
- **Part 3 – Kalman filter**: not started

## Build and run

```bash
cmake -S . -B build
cmake --build build
./build/orbit_sim                   # propagates the ISS (data/iss.txt) for 24 h
ctest --test-dir build              # runs the tests
```
Plotting:

```bash
python scripts/plot_orbit.py        # plots output/orbit.csv, also saves output/orbit.png
python scripts/GMAT_Comparison.py   # plots the the difference between output/orbit.csv and the GMAT results
```

In your IDE: open the folder, run `orbit_sim`, then run the Python script.

### Options

```
orbit_sim --tle FILE      TLE text file (default data/iss.txt)
          --sat N|NAME    which satellite in the file: index (0 = first) or part of its name
          --hours H       propagation time in hours (default 24)
          --step S        RK4 step in seconds (default 10)
          --log S         CSV output interval in seconds (default 60)
          --no-j2         two-body gravity only
          --out FILE      output CSV (default output/orbit.csv)
```

Set these under Run → Edit Configurations → Program arguments.

### Importing other satellites

Save TLEs from [SatCat](https://www.satcat.com/) (or any other TLE source) as a `.txt` file. Both 2-line and 3-line (with a name) formats work, and a file can hold many satellites:

```
orbit_sim --tle data/my_sats.txt --sat "HUBBLE"
```

TLEs don't update: refresh `data/iss.txt` from SatCat (catalog number 25544) for an updated orbit.

## How it works

1. `tle.h` reads the TLE and checks the checksums.
2. `sgp4_epoch.h` converts the TLE into position and velocity at its epoch.
   TLE elements are SGP4 "mean" elements, so this step evaluates SGP4 once at
   t = 0. It matches the official SGP4 code to within 1 cm for near-Earth orbits.
3. `propagator.h` integrates `r'' = a_gravity(r)` with RK4 from that state.
4. `frames.h` / `astro_time.h` rotate into the Earth-fixed frame (GMST) for latitude, longitude, and altitude.

**Accuracy (ISS):** within about 3.5 km of SGP4 after 24 h. The remaining
differences are mostly drag and higher gravity terms, which aren't modeled yet.

**Limits:**
- No drag, Sun/Moon gravity, or solar pressure yet.
- For orbits longer than 225 min (GPS, GEO), the starting state skips SGP4's
  Sun/Moon terms and is typically 10–20 km off. The program prints a warning.

## Comparison with NASA's General Mission Analysis Tool

I then compared the output of my simulation with a GMAT script. The GMAT script uses the same RK4 solver and satellite TLE. It was then plotted against my output using the Python script `GMAT_Comparison.py`.
The comparisons I made:

1. Altitude

     i. The simulation and GMAT altitude plotted against each other
   
     ii. The error between the data sources
   
3. RAAN Drift

     i. The RAAN drift of both plotted against each other.
   
     ii. The error of the RAAN drift between sources.

## Output

![Orbit Simulator Output](./output/orbit.png)
<p align="center"><i>Figure 1. Orbit Simulator Output</i></p>

![GMAT Comparison](./output/satsim_vs_gmat.png)
<p align="center"><i>Figure 2. GMAT Comparison</i></p>

## Layout

The library is built as a static library (`satsim`): declarations in `include/satsim/*.h`, implementations in `src/*.cc`.

| File | What it does |
|---|---|
| `satsim/linalg.h` | Vectors, 3x3 matrices, quaternions (shared with Part 2) |
| `satsim/constants.h` | Earth constants (WGS-84), pi |
| `satsim/astro_time.h` | Julian dates, TLE epochs, sidereal time |
| `satsim/tle.h` | TLE file reader |
| `satsim/sgp4_epoch.h` | TLE → position/velocity at epoch |
| `satsim/orbit_state.h` | Position/velocity state type |
| `satsim/kepler.h` | Orbital elements ↔ position/velocity |
| `satsim/propagator.h` | Gravity model (two-body + J2) and the RK4 step |
| `satsim/frames.h` | Inertial → Earth-fixed, latitude/longitude/altitude |
| `apps/orbit_sim.cc` | Command-line program, CSV output |
| `tests/test_orbit.cc` | Checks against SGP4, Kepler and J2 theory |
| `scripts/plot_orbit.py` | 3D orbit, ground track, altitude, RAAN plots |
| `data/iss.txt` | Default satellite (ISS) |

## Part 2: attitude control

The attitude simulator (reaction wheels, detumble/pointing control) lives in `attitude/`. It is off by default. To build it, add `-DSATSIM_BUILD_ATTITUDE=ON` to the CMake options. It still uses its own simple circular orbit; connecting it to this propagator will be added in a future version.

### Output

![Attitude Control Output](./output/attitude_output.png)
<p align="center"><i>Figure 3. Attitude Control Output</i></p>

## Conventions

- SI units and radians in the code; the CSV uses km, km/s, and degrees.
- Orbit frame: TEME (the frame TLEs are defined in), treated as inertial.
- Quaternions (Part 2): scalar last, inertial → body.

## Acknowledgments

Parts of this project were developed with the assistance of Claude (Anthropic's AI model), used for design discussion, code generation, and review. All code was reviewed, tested, and integrated by me, and I am responsible for its correctness.
