# Code style

SatSim follows the [Google C++ Style Guide](https://google.github.io/styleguide/cppguide.html).
Formatting comes from `.clang-format` (`BasedOnStyle: Google`). CLion applies it
when ClangFormat is turned on (Settings → Editor → Code Style → C/C++).

## Quick reference

| Thing | Rule | Example |
|---|---|---|
| Files | `snake_case.h` / `.cc`, no names that clash with system headers | `astro_time.h` (not `time.h`), `linalg.h` (not `math.h`) |
| Header guards | `SATSIM_<PATH>_<FILE>_H_` | `SATSIM_KEPLER_H_`, `SATSIM_ATTITUDE_CONTROLLER_H_` |
| Includes | Full path from the include root, ordered: own header, C, C++, project | `#include "satsim/kepler.h"` |
| Types | `PascalCase` | `OrbitState`, `ControlMode` |
| Functions | `PascalCase`; simple accessors in `snake_case` | `Rk4Step()`, `sim.state()`, `set_inertia()` |
| Variables, struct fields | `snake_case` | `epoch_jd`, `wheel_speed` |
| Class data members | `snake_case_` | `inertia_inv_` |
| Constants, enumerators | `kPascalCase` | `kEarthMu`, `ControlMode::kPointing` |
| Macros | `SATSIM_` prefix, avoid | `SATSIM_CHECK` (tests only) |
| Indent / line length | 2 spaces, 80 columns | |
| Header bodies | Only short (≤ ~10 line) functions inline; the rest in `.cc` | |
| Outputs | Return values, not output parameters | `OrbitState TleToState(const Tle&)` |
| Structs vs classes | `struct` for passive data; `class` once there is an invariant | `Spacecraft` keeps `inertia_inv_` in sync, so it is a class |
| Internal helpers | Unnamed namespace in the `.cc` file | `TleChecksumOk()` in `tle.cc` |
| Integers | `int`, or `int64_t` when it may be large; never `long` | step counter in `orbit_sim.cc` |

## Deliberate deviations

1. **Math notation in variable names.** Single-letter or subscripted symbols keep
   their capitals when they match the reference equations: `C` (DCM), `I`
   (inertia), `E`/`M` (eccentric/mean anomaly), `R`, `N`, `T`, `Ct`, `I_bus`, `H0`.
   Checking code against Vallado or Markley & Crassidis is far easier this way.
   Everything else is `snake_case`.
2. **SGP4 code mirrors the reference.** `TleToState()` keeps the variable names of
   Vallado's reference code (`ecco`, `nodeo`, `xke`, …) and stays one ~100-line
   function, so it can be compared with the reference line by line. Google
   suggests ~40 lines per function.
3. **Exceptions at the I/O boundary.** Google bans exceptions. Here TLE parsing and
   the command-line program throw `std::runtime_error` (and `std::stod` throws
   anyway); the numerical code never throws. Revisit if this code ever runs
   somewhere that forbids exceptions: switch to `std::optional` or a status type.
4. **`std::filesystem` is used.** cpplint flags it because Google has its own
   internal file library; that reason doesn't apply here.
5. **No GoogleTest.** The project has no third-party dependencies, so the tests
   use a small `SATSIM_CHECK` macro. GoogleTest via CMake `FetchContent` is the
   natural upgrade.
6. **Attitude header guards** use `SATSIM_ATTITUDE_…` (cpplint with
   `--root=attitude/include` suggests `ATTITUDE_…`); the project prefix keeps
   them unique.
7. **No license header** in each file (Google requires one); add it before
   publishing.

## Checking

```bash
clang-format --dry-run --Werror $(git ls-files '*.h' '*.cc')
pip install cpplint
cpplint --root=include --filter=-legal/copyright,-build/include_subdir,-build/c++17 \
    include/satsim/*.h src/*.cc apps/*.cc tests/*.cc
```
