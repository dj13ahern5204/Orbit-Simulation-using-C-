// (Part 2) Example run: slew a tumbling spacecraft to Sun pointing.
//
// Usage:  attitude_demo [output.csv]
// Writes a CSV time history for plotting with
// attitude/scripts/plot_attitude.py, and prints a short summary to the
// console. Default output: <project>/output/attitude_output.csv

#include <cstdio>
#include <filesystem>
#include <iostream>
#include <string>

#include "attitude/attitude_state.h"
#include "attitude/circular_orbit.h"
#include "attitude/controller.h"
#include "attitude/simulator.h"
#include "attitude/spacecraft.h"
#include "satsim/constants.h"
#include "satsim/linalg.h"

// Set by CMake to <project>/output. Falls back to the current folder.
#ifndef ATTITUDE_OUTPUT_DIR
#define ATTITUDE_OUTPUT_DIR "."
#endif

namespace satsim {
namespace {

namespace fs = std::filesystem;

int Run(const fs::path& out_path) {
  // Make output/ if missing.
  if (out_path.has_parent_path())
    fs::create_directories(out_path.parent_path());

  // ---- Set up the scenario -------------------------------------------------
  SimulatorConfig config;
  config.spacecraft.set_inertia(InertiaFromGeometry(SpacecraftGeometry{}));
  // 550 km sun-synchronous orbit; Sun at RA/Dec 250/-22 deg.
  config.environment.orbit = CircularOrbit(550.0, 97.5, 280.0, 0.0);
  config.environment.sun_dir = SunDirection(250.0, -22.0);
  // Panels to the Sun, -z to zenith.
  config.control.mode = ControlMode::kPointing;

  // Initial attitude (yaw, pitch, roll) and tumble rate.
  AttitudeState initial;
  initial.q =
      DcmToQuat(Euler321ToDcm(DegToRad(40.0), DegToRad(-20.0), DegToRad(60.0)));
  initial.omega = {DegToRad(0.4), DegToRad(-0.3), DegToRad(0.6)};
  initial.wheel_speed = {0.0, 0.0, 0.0};

  Simulator sim(config, initial);

  const double dt = 0.1;          // Integration step [s].
  const double duration = 600.0;  // Total simulated time [s].
  const double log_every = 1.0;   // CSV output interval [s].

  // ---- Run and log ---------------------------------------------------------
  std::FILE* f = std::fopen(out_path.string().c_str(), "w");
  if (f == nullptr) {
    std::cerr << "Could not open " << out_path.string() << " for writing\n";
    return 1;
  }
  std::fprintf(f,
               "t_s,q1,q2,q3,q4,wx_dps,wy_dps,wz_dps,"
               "wheel_x_rpm,wheel_y_rpm,wheel_z_rpm,u_x_Nm,u_y_Nm,u_z_Nm,"
               "error_deg\n");

  const double radps_to_rpm = 60.0 / (2.0 * kPi);
  const int steps = static_cast<int>(duration / dt + 0.5);
  const int log_stride = static_cast<int>(log_every / dt + 0.5);
  const Vec3 H0 = sim.AngularMomentumInertial();

  for (int k = 0; k <= steps; ++k) {
    if (k > 0) sim.Step(dt);
    if (k % log_stride != 0) continue;

    const AttitudeState& s = sim.state();
    const ControlOutput& c = sim.last_control();
    std::fprintf(
        f,
        "%.3f,%.9f,%.9f,%.9f,%.9f,%.6f,%.6f,%.6f,%.3f,%.3f,%.3f,"
        "%.6f,%.6f,%.6f,%.6f\n",
        sim.time(), s.q.v[0], s.q.v[1], s.q.v[2], s.q.s, RadToDeg(s.omega[0]),
        RadToDeg(s.omega[1]), RadToDeg(s.omega[2]),
        s.wheel_speed[0] * radps_to_rpm, s.wheel_speed[1] * radps_to_rpm,
        s.wheel_speed[2] * radps_to_rpm, c.wheel_torque[0], c.wheel_torque[1],
        c.wheel_torque[2], c.has_pointing_error ? c.pointing_error_deg : 0.0);
  }
  std::fclose(f);

  // ---- Summary -------------------------------------------------------------
  const Vec3 H1 = sim.AngularMomentumInertial();
  std::printf("Simulated %.0f s with dt = %.2f s\n", duration, dt);
  std::printf("Final pointing error : %.4f deg\n",
              sim.last_control().pointing_error_deg);
  std::printf(
      "Momentum drift       : %.3e N m s (should be ~0 with no "
      "disturbances)\n",
      Norm(H1 - H0));
  // Full path, so it's easy to find.
  std::printf("Wrote %s\n", fs::absolute(out_path).string().c_str());
  return 0;
}

}  // namespace
}  // namespace satsim

int main(int argc, char** argv) {
  namespace fs = std::filesystem;
  const fs::path out_path =
      argc > 1 ? fs::path(argv[1])
               : fs::path(ATTITUDE_OUTPUT_DIR) / "attitude_output.csv";
  return satsim::Run(out_path);
}
