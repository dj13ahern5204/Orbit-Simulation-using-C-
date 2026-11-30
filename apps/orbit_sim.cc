// Orbit propagator: reads a TLE, propagates with RK4, writes a CSV.
//
// Usage:  orbit_sim [options]
//   --tle FILE    TLE text file (default: <project>/data/iss.txt)
//   --sat N|NAME  which satellite in the file: index (0 = first) or part of
//                 its name
//   --hours H     how long to propagate [hours]        (default 24)
//   --step S      RK4 integration step [s]              (default 10)
//   --log S       CSV output interval [s]               (default 60)
//   --no-j2       two-body gravity only (no Earth oblateness)
//   --out FILE    output CSV (default: <project>/output/orbit.csv)
//
// Plot the result with:  python scripts/plot_orbit.py

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "satsim/astro_time.h"
#include "satsim/constants.h"
#include "satsim/frames.h"
#include "satsim/kepler.h"
#include "satsim/linalg.h"
#include "satsim/orbit_state.h"
#include "satsim/propagator.h"
#include "satsim/sgp4_epoch.h"
#include "satsim/tle.h"

// Folders set by CMake so the program works from any working directory
// (CLion runs programs from cmake-build-*/). Fall back to the current folder.
#ifndef SATSIM_DATA_DIR
#define SATSIM_DATA_DIR "data"
#endif
#ifndef SATSIM_OUTPUT_DIR
#define SATSIM_OUTPUT_DIR "output"
#endif

namespace satsim {
namespace {

namespace fs = std::filesystem;

// Command-line settings with their defaults.
struct Options {
  std::string tle_path = (fs::path(SATSIM_DATA_DIR) / "iss.txt").string();
  std::string satellite = "0";
  double hours = 24.0;
  double step = 10.0;
  double log_interval = 60.0;
  bool j2 = true;
  std::string out_path = (fs::path(SATSIM_OUTPUT_DIR) / "orbit.csv").string();
};

void PrintUsage() {
  std::cout << "Usage: orbit_sim [--tle FILE] [--sat N|NAME] [--hours H] "
               "[--step S] [--log S] [--no-j2] [--out FILE]\n";
}

// Very small argument parser: "--key value" pairs plus the "--no-j2" flag.
Options ParseArgs(int argc, char** argv) {
  Options o;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::runtime_error("Missing value after " + arg);
      return argv[++i];
    };
    if (arg == "--tle") {
      o.tle_path = next();
    } else if (arg == "--sat") {
      o.satellite = next();
    } else if (arg == "--hours") {
      o.hours = std::stod(next());
    } else if (arg == "--step") {
      o.step = std::stod(next());
    } else if (arg == "--log") {
      o.log_interval = std::stod(next());
    } else if (arg == "--out") {
      o.out_path = next();
    } else if (arg == "--no-j2") {
      o.j2 = false;
    } else if (arg == "--help" || arg == "-h") {
      PrintUsage();
      std::exit(0);
    } else {
      throw std::runtime_error("Unknown option: " + arg);
    }
  }
  if (o.hours <= 0 || o.step <= 0 || o.log_interval <= 0) {
    throw std::runtime_error("--hours, --step and --log must be positive");
  }
  return o;
}

// Picks a satellite by index ("2") or by part of its name ("ZARYA").
const Tle& SelectSatellite(const std::vector<Tle>& tles,
                           const std::string& key) {
  const bool is_number =
      !key.empty() && key.find_first_not_of("0123456789") == std::string::npos;
  if (is_number) {
    const std::size_t idx = std::stoul(key);
    if (idx < tles.size()) return tles[idx];
    throw std::runtime_error("--sat " + key + " is out of range (file has " +
                             std::to_string(tles.size()) + ")");
  }
  for (const Tle& t : tles) {
    if (t.name.find(key) != std::string::npos) return t;
  }
  throw std::runtime_error("No satellite named '" + key + "' in the TLE file");
}

int Run(const Options& opt) {
  // ---- Load the satellite --------------------------------------------------
  const std::vector<Tle> tles = ReadTleFile(opt.tle_path);
  const Tle& tle = SelectSatellite(tles, opt.satellite);
  std::printf("TLE file : %s (%d satellite%s)\n", opt.tle_path.c_str(),
              static_cast<int>(tles.size()), tles.size() == 1 ? "" : "s");
  std::printf("Satellite: %s (catalog %d)\n", tle.name.c_str(),
              tle.catalog_number);
  std::printf("Epoch    : %s\n", JulianDateToString(tle.epoch_jd).c_str());

  OrbitState state = TleToState(tle);
  const ForceModel model{opt.j2};

  const OrbitalElements el0 = StateToElements(state);
  const double period = 2.0 * kPi * std::sqrt(el0.a * el0.a * el0.a / kEarthMu);
  std::printf(
      "Orbit    : a = %.1f km, e = %.5f, i = %.3f deg, RAAN = %.3f deg, AOP = %.3f deg, TA = %.3f deg, period = %.1f min\n",
      el0.a / 1e3, el0.e, RadToDeg(el0.i), RadToDeg(el0.raan), RadToDeg(el0.argp), RadToDeg(el0.nu), period / 60.0);
  if (period > 225.0 * 60.0) {
    std::printf(
        "WARNING  : period > 225 min ('deep space'). The starting state skips "
        "SGP4's Sun/Moon\n"
        "           terms (typically 10-20 km off) and the propagator has no "
        "Sun/Moon gravity yet.\n");
  }
  std::printf("Model    : RK4, step %.1f s, %s, %.1f h\n", opt.step,
              opt.j2 ? "two-body + J2" : "two-body", opt.hours);

  // ---- Open the CSV --------------------------------------------------------
  const fs::path out_path(opt.out_path);
  if (out_path.has_parent_path())
    fs::create_directories(out_path.parent_path());
  std::FILE* f = std::fopen(out_path.string().c_str(), "w");
  if (f == nullptr) {
    throw std::runtime_error("Could not open " + out_path.string() +
                             " for writing");
  }

  // Lines starting with '#' are metadata for the plot script.
  std::fprintf(f, "# name: %s\n# epoch: %s\n# model: %s\n", tle.name.c_str(),
               JulianDateToString(tle.epoch_jd).c_str(),
               opt.j2 ? "two-body + J2" : "two-body");
  std::fprintf(f,
               "t_s,x_km,y_km,z_km,vx_kms,vy_kms,vz_kms,lat_deg,lon_deg,alt_km,"
               "a_km,e,i_deg,raan_deg,argp_deg\n");

  // Writes one CSV row for the state at time t (seconds since epoch).
  auto write_row = [&](double t, const OrbitState& s) {
    const Geodetic g = EarthFixedToGeodetic(
        InertialToEarthFixed(s.r, tle.epoch_jd + t / kSecondsPerDay));
    const OrbitalElements el = StateToElements(s);
    std::fprintf(f,
                 "%.1f,%.4f,%.4f,%.4f,%.7f,%.7f,%.7f,%.5f,%.5f,%.4f,%.4f,%.7f,"
                 "%.5f,%.5f,%.5f\n",
                 t, s.r[0] / 1e3, s.r[1] / 1e3, s.r[2] / 1e3, s.v[0] / 1e3,
                 s.v[1] / 1e3, s.v[2] / 1e3, RadToDeg(g.lat), RadToDeg(g.lon),
                 g.alt / 1e3, el.a / 1e3, el.e, RadToDeg(el.i),
                 RadToDeg(el.raan), RadToDeg(el.argp));
  };

  // ---- Propagate -----------------------------------------------------------
  const double duration = opt.hours * 3600.0;
  const int64_t steps =
      static_cast<int64_t>(std::llround(std::ceil(duration / opt.step)));
  const int64_t log_stride = std::max<int64_t>(
      1, static_cast<int64_t>(std::llround(opt.log_interval / opt.step)));
  // Step adjusted so we land exactly on the end time.
  const double dt = duration / steps;
  const double energy0 = SpecificEnergy(state, model);

  write_row(0.0, state);
  for (int64_t k = 1; k <= steps; ++k) {
    state = Rk4Step(state, dt, model);
    if (k % log_stride == 0 || k == steps) write_row(k * dt, state);
  }
  std::fclose(f);

  // ---- Summary -------------------------------------------------------------
  const OrbitalElements el1 = StateToElements(state);
  double d_raan = RadToDeg(el1.raan - el0.raan);
  if (d_raan > 180) d_raan -= 360;
  if (d_raan < -180) d_raan += 360;
  const double energy_error =
      std::fabs((SpecificEnergy(state, model) - energy0) / energy0);
  std::printf("RAAN change over run : %+.3f deg\n", d_raan);
  std::printf("Relative energy error: %.2e (integration accuracy check)\n",
              energy_error);
  std::printf("Wrote %s\n", fs::absolute(out_path).string().c_str());
  return 0;
}

}  // namespace
}  // namespace satsim

int main(int argc, char** argv) {
  try {
    return satsim::Run(satsim::ParseArgs(argc, argv));
  } catch (const std::exception& e) {
    std::cerr << "Error: " << e.what() << "\n";
    satsim::PrintUsage();
    return 1;
  }
}
