// Sanity tests for the attitude simulator. No test framework: each
// SATSIM_CHECK prints a pass/fail line and the program returns non-zero if
// anything failed, which is all CTest needs. Run with `ctest` from the build
// folder.

#include <algorithm>
#include <cmath>
#include <cstdio>

#include "attitude/attitude_state.h"
#include "attitude/controller.h"
#include "attitude/simulator.h"
#include "attitude/spacecraft.h"
#include "satsim/linalg.h"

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

double MaxAbsDiff(const Mat3& A, const Mat3& B) {
  double m = 0.0;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      m = std::max(m, std::fabs(A(i, j) - B(i, j)));
    }
  }
  return m;
}

// Returns a default scenario similar to attitude_demo.
Simulator MakeSim(ControlMode mode) {
  SimulatorConfig config;
  config.spacecraft.set_inertia(InertiaFromGeometry(SpacecraftGeometry{}));
  config.control.mode = mode;
  AttitudeState initial;
  initial.q =
      DcmToQuat(Euler321ToDcm(DegToRad(40), DegToRad(-20), DegToRad(60)));
  initial.omega = {DegToRad(0.4), DegToRad(-0.3), DegToRad(0.6)};
  return Simulator(config, initial);
}

void TestRotationConversions() {
  const Mat3 C = Euler321ToDcm(DegToRad(40), DegToRad(-20), DegToRad(60));
  SATSIM_CHECK(MaxAbsDiff(C, QuatToDcm(DcmToQuat(C))) < 1e-12,
               "DCM -> quaternion -> DCM round trip");
  const Vec3 e = DcmToEuler321(C);
  SATSIM_CHECK(std::fabs(RadToDeg(e[0]) - 40) < 1e-9 &&
                   std::fabs(RadToDeg(e[1]) + 20) < 1e-9 &&
                   std::fabs(RadToDeg(e[2]) - 60) < 1e-9,
               "Euler 3-2-1 round trip");
  SATSIM_CHECK(MaxAbsDiff(C * Transpose(C), Mat3::Identity()) < 1e-12,
               "DCM is orthonormal");
}

void TestInverse() {
  const Mat3 I = InertiaFromGeometry(SpacecraftGeometry{});
  SATSIM_CHECK(MaxAbsDiff(I * Inverse(I), Mat3::Identity()) < 1e-12,
               "Inertia * inverse = identity");
}

void TestTriad() {
  const Vec3 pb{0, 1, 0}, sb{0, 0, -1}, pi = Normalized(Vec3{1, 2, 3}),
                                        si{0, 0, 1};
  const Mat3 C = Triad(pb, sb, pi, si);
  SATSIM_CHECK(Norm(C * pi - pb) < 1e-12,
               "TRIAD maps primary inertial vector onto primary body axis");
}

void TestTorqueFreeConservation() {
  // Wheels off: rotational energy and inertial momentum conserved.
  Simulator sim = MakeSim(ControlMode::kOff);
  auto energy = [&sim] {
    const Vec3& w = sim.state().omega;
    return 0.5 * Dot(w, sim.config().spacecraft.inertia() * w);
  };
  const double energy0 = energy();
  const Vec3 H0 = sim.AngularMomentumInertial();
  for (int k = 0; k < 6000; ++k) sim.Step(0.1);
  SATSIM_CHECK(std::fabs(energy() - energy0) / energy0 < 1e-9,
               "Energy conserved (torque-free, 600 s)");
  SATSIM_CHECK(Norm(sim.AngularMomentumInertial() - H0) / Norm(H0) < 1e-9,
               "Momentum conserved (torque-free)");
}

void TestControlledConservation() {
  // Wheel torques are internal, so total momentum is conserved under control.
  Simulator sim = MakeSim(ControlMode::kPointing);
  const Vec3 H0 = sim.AngularMomentumInertial();
  for (int k = 0; k < 6000; ++k) sim.Step(0.1);
  SATSIM_CHECK(Norm(sim.AngularMomentumInertial() - H0) < 1e-8,
               "Momentum conserved with wheel control");
}

void TestControllerPerformance() {
  Simulator sim = MakeSim(ControlMode::kDetumble);
  for (int k = 0; k < 3000; ++k) sim.Step(0.1);
  SATSIM_CHECK(RadToDeg(Norm(sim.state().omega)) < 1e-3,
               "Detumble reduces body rate below 0.001 deg/s in 300 s");

  sim = MakeSim(ControlMode::kHoldAttitude);
  for (int k = 0; k < 3000; ++k) sim.Step(0.1);
  SATSIM_CHECK(sim.last_control().pointing_error_deg < 0.01,
               "HoldAttitude converges below 0.01 deg in 300 s");

  sim = MakeSim(ControlMode::kPointing);
  for (int k = 0; k < 6000; ++k) sim.Step(0.1);
  SATSIM_CHECK(sim.last_control().pointing_error_deg < 0.01,
               "Sun pointing converges below 0.01 deg in 600 s");
}

}  // namespace
}  // namespace satsim

int main() {
  satsim::TestRotationConversions();
  satsim::TestInverse();
  satsim::TestTriad();
  satsim::TestTorqueFreeConservation();
  satsim::TestControlledConservation();
  satsim::TestControllerPerformance();

  const int failures = satsim::failures;
  std::printf("\n%s (%d failure%s)\n", failures ? "FAILED" : "ALL PASSED",
              failures, failures == 1 ? "" : "s");
  return failures ? 1 : 0;
}
