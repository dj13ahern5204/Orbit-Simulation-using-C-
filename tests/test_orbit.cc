// Sanity tests for the orbit propagator. No test framework: each SATSIM_CHECK
// prints pass/fail and the program returns non-zero on any failure, which is
// all CTest needs. Run with `ctest` from the build folder.

#include <cmath>
#include <cstdio>
#include <exception>
#include <string>

#include "satsim/astro_time.h"
#include "satsim/constants.h"
#include "satsim/frames.h"
#include "satsim/kepler.h"
#include "satsim/linalg.h"
#include "satsim/orbit_state.h"
#include "satsim/propagator.h"
#include "satsim/sgp4_epoch.h"
#include "satsim/tle.h"

// Prints a pass/fail line; counts failures in satsim::failures.
#define SATSIM_CHECK(cond, name)                     \
  do {                                               \
    if (cond) {                                      \
      std::printf("[PASS] %s\n", name);              \
    } else {                                         \
      std::printf("[FAIL] %s  (%s)\n", name, #cond); \
      ++failures;                                    \
    }                                                \
  } while (0)

namespace satsim {
namespace {

int failures = 0;

// ISS TLE (same as data/iss.txt).
constexpr char kIssLine1[] =
    "1 25544U 98067A   26278.49823669  .00005123  00000+0  10196-3 0  9992";
constexpr char kIssLine2[] =
    "2 25544  51.6314 114.1795 0006877 225.7345 134.3079 15.48742155588859";

// Returns the difference between two angles, wrapped to [-pi, pi].
double AngleDiff(double a, double b) {
  return std::remainder(a - b, 2.0 * kPi);
}

void TestTime() {
  SATSIM_CHECK(std::fabs(JulianDate(2000, 1, 1, 12) - kJ2000) < 1e-9,
               "Julian date of J2000");
  SATSIM_CHECK(std::fabs(RadToDeg(Gmst(kJ2000)) - 280.46061837) < 1e-6,
               "GMST at J2000 = 280.4606 deg");
  SATSIM_CHECK(JulianDateToString(kJ2000) == "2000-01-01 12:00:00.000 UTC",
               "Julian date -> string");
}

void TestTleParsing() {
  const Tle t = ParseTle("ISS (ZARYA)", kIssLine1, kIssLine2);
  SATSIM_CHECK(t.catalog_number == 25544, "TLE catalog number");
  SATSIM_CHECK(std::fabs(t.inclination_deg - 51.6314) < 1e-12 &&
                   std::fabs(t.raan_deg - 114.1795) < 1e-12,
               "TLE inclination and RAAN");
  SATSIM_CHECK(std::fabs(t.eccentricity - 0.0006877) < 1e-15,
               "TLE eccentricity (implied decimal)");
  SATSIM_CHECK(std::fabs(t.mean_motion_rev_per_day - 15.48742155) < 1e-12,
               "TLE mean motion");
  SATSIM_CHECK(std::fabs(t.bstar - 0.10196e-3) < 1e-15, "TLE B* drag term");
  SATSIM_CHECK(JulianDateToString(t.epoch_jd).rfind("2026-10-05", 0) == 0,
               "TLE epoch = 2026 day 278 = Oct 5");

  std::string bad = kIssLine2;
  bad[10] = '7';  // Corrupt one digit.
  bool threw = false;
  try {
    ParseTle("bad", kIssLine1, bad);
  } catch (const std::exception&) {
    threw = true;
  }
  SATSIM_CHECK(threw, "Corrupted TLE is rejected by checksum");
}

void TestKeplerConversions() {
  const double E = SolveKepler(1.0, 0.7);
  SATSIM_CHECK(std::fabs(E - 0.7 * std::sin(E) - 1.0) < 1e-13,
               "Kepler equation solved");

  const OrbitalElements el{7000e3,          0.1,
                           DegToRad(51.6),  DegToRad(114.0),
                           DegToRad(225.0), DegToRad(30.0)};
  const OrbitalElements back = StateToElements(ElementsToState(el));
  SATSIM_CHECK(std::fabs(back.a - el.a) < 1e-4 &&
                   std::fabs(back.e - el.e) < 1e-12 &&
                   std::fabs(AngleDiff(back.i, el.i)) < 1e-12 &&
                   std::fabs(AngleDiff(back.raan, el.raan)) < 1e-12 &&
                   std::fabs(AngleDiff(back.argp, el.argp)) < 1e-10 &&
                   std::fabs(AngleDiff(back.nu, el.nu)) < 1e-10,
               "Elements -> state -> elements round trip");
}

void TestTleToState() {
  // Reference values from the official SGP4 code (python-sgp4 package) for
  // this TLE.
  const Vec3 r_ref{-2786.297990e3, 6205.740660e3, -0.004659e3};
  const Vec3 v_ref{-4.332331156e3, -1.948261442e3, 6.004356189e3};
  const OrbitState s = TleToState(ParseTle("ISS", kIssLine1, kIssLine2));
  SATSIM_CHECK(Norm(s.r - r_ref) < 0.01 && Norm(s.v - v_ref) < 1e-5,
               "ISS epoch state matches official SGP4 (< 1 cm)");
}

void TestGeodetic() {
  const Geodetic eq = EarthFixedToGeodetic({kEarthRadius + 400e3, 0, 0});
  SATSIM_CHECK(std::fabs(eq.lat) < 1e-12 && std::fabs(eq.alt - 400e3) < 1e-6,
               "Geodetic: equator, 400 km");
  const double b = kEarthRadius * (1 - kEarthFlattening);  // Polar radius.
  const Geodetic pole = EarthFixedToGeodetic({0, 0, b});
  SATSIM_CHECK(
      std::fabs(RadToDeg(pole.lat) - 90) < 1e-9 && std::fabs(pole.alt) < 1e-6,
      "Geodetic: north pole surface");
}

void TestTwoBodyPropagation() {
  // RK4 must match the exact Kepler solution after one day.
  const OrbitalElements el{6795e3,          0.0007,          DegToRad(51.6),
                           DegToRad(114.0), DegToRad(225.0), 0.0};
  OrbitState s = ElementsToState(el);
  const ForceModel two_body{false};
  const double energy0 = SpecificEnergy(s, two_body);
  for (int k = 0; k < 8640; ++k) s = Rk4Step(s, 10.0, two_body);

  const double n = std::sqrt(kEarthMu / (el.a * el.a * el.a));
  OrbitalElements exact = el;
  exact.nu = TrueFromEccentric(
      SolveKepler(MeanFromTrue(el.nu, el.e) + n * 86400.0, el.e), el.e);
  const double pos_err = Norm(s.r - ElementsToState(exact).r);
  std::printf("       two-body position error after 1 day: %.3f m\n", pos_err);
  SATSIM_CHECK(
      pos_err < 1.0,
      "Two-body RK4 matches Kepler within 1 m after 1 day (10 s step)");
  SATSIM_CHECK(
      std::fabs((SpecificEnergy(s, two_body) - energy0) / energy0) < 1e-8,
      "Two-body energy conserved to 1e-8 (RK4 drifts slightly)");
}

void TestJ2Propagation() {
  // Energy conserved, and RAAN drifts at the analytic secular rate
  //   dRAAN/dt = -1.5 n J2 (Re/p)^2 cos(i)
  // (allowing a little for J2's short-period wiggles in the osculating RAAN).
  const OrbitalElements el{6795e3,          0.0007,          DegToRad(51.6),
                           DegToRad(114.0), DegToRad(225.0), 0.0};
  OrbitState s = ElementsToState(el);
  const ForceModel with_j2{true};
  const double energy0 = SpecificEnergy(s, with_j2);
  const double raan0 = StateToElements(s).raan;
  for (int k = 0; k < 8640; ++k) s = Rk4Step(s, 10.0, with_j2);

  SATSIM_CHECK(
      std::fabs((SpecificEnergy(s, with_j2) - energy0) / energy0) < 1e-8,
      "J2 energy conserved to 1e-8 (force matches potential)");

  const double n = std::sqrt(kEarthMu / (el.a * el.a * el.a));
  const double p = el.a * (1 - el.e * el.e);
  const double rate_analytic =
      -1.5 * n * kEarthJ2 * std::pow(kEarthRadius / p, 2) * std::cos(el.i);
  const double drift_sim = RadToDeg(AngleDiff(StateToElements(s).raan, raan0));
  const double drift_analytic = RadToDeg(rate_analytic * 86400.0);
  std::printf(
      "       RAAN drift in 1 day: simulated %.4f deg, analytic %.4f "
      "deg\n",
      drift_sim, drift_analytic);
  SATSIM_CHECK(
      std::fabs(drift_sim - drift_analytic) < 0.05 * std::fabs(drift_analytic),
      "J2 RAAN drift within 5% of theory");
}

}  // namespace
}  // namespace satsim

int main() {
  satsim::TestTime();
  satsim::TestTleParsing();
  satsim::TestKeplerConversions();
  satsim::TestTleToState();
  satsim::TestGeodetic();
  satsim::TestTwoBodyPropagation();
  satsim::TestJ2Propagation();

  const int failures = satsim::failures;
  std::printf("\n%s (%d failure%s)\n", failures ? "FAILED" : "ALL PASSED",
              failures, failures == 1 ? "" : "s");
  return failures ? 1 : 0;
}
