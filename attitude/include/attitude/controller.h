// Attitude controller that commands the reaction wheels.
//
// Modes:
//   kOff          - wheels produce no torque.
//   kDetumble     - damp the body rates to zero.
//   kHoldAttitude - hold a fixed inertial attitude (a quaternion).
//   kPointing     - point a body axis at a target (Sun, nadir, ...) using
//                   TRIAD, with a second axis constraining the rotation about
//                   it.
//
// Control law (quaternion PD + optional gyroscopic compensation):
//   desired body accel   a = -2 wn^2 * qe_v - 2 zeta wn * (w - w_target)
//   body torque needed   L = I a + w x (I w + h_wheels)
//   wheel motor torque   u = -L         (the body feels -u, so this produces L)
// For small errors qe_v ~ angle/2, so each axis behaves like a 2nd-order system
// with natural frequency wn [rad/s] and damping ratio zeta.

#ifndef SATSIM_ATTITUDE_CONTROLLER_H_
#define SATSIM_ATTITUDE_CONTROLLER_H_

#include <cmath>

#include "attitude/attitude_state.h"
#include "attitude/circular_orbit.h"
#include "attitude/spacecraft.h"
#include "satsim/linalg.h"

namespace satsim {

enum class ControlMode { kOff, kDetumble, kHoldAttitude, kPointing };

// Inertial directions a body axis can be pointed at.
enum class Target { kSun, kNadir, kZenith, kOrbitNormal, kVelocity };

struct ControllerSettings {
  ControlMode mode = ControlMode::kPointing;
  double natural_freq = 0.15;     // wn [rad/s].
  double damping = 0.9;           // zeta [-].
  bool gyro_compensation = true;  // Cancel the w x H coupling term.

  // kHoldAttitude: desired inertial -> body quaternion.
  Quat hold_attitude{};

  // kPointing: primary_body_axis points exactly at primary_target;
  // secondary_body_axis points as close as possible to secondary_target.
  // Default: solar-panel normal (canted 30 deg) at the Sun, body -z toward
  // zenith.
  Vec3 primary_body_axis{0.0, std::cos(DegToRad(30.0)),
                         -std::sin(DegToRad(30.0))};
  Target primary_target = Target::kSun;
  Vec3 secondary_body_axis{0.0, 0.0, -1.0};
  Target secondary_target = Target::kZenith;
};

// What the controller produced on one step.
struct ControlOutput {
  // Motor torque on each wheel [N m]; the body feels the negative.
  Vec3 wheel_torque;
  bool has_pointing_error = false;  // True in kHoldAttitude / kPointing.
  double pointing_error_deg = 0.0;  // Total attitude error angle [deg].
};

// Returns the inertial unit vector for `target`, given the spacecraft's
// position r and velocity v.
Vec3 TargetDirection(Target target, const Environment& env, const Vec3& r,
                     const Vec3& v);

// Returns the desired inertial -> body DCM at time t.
Mat3 TargetDcm(const ControllerSettings& cs, const Environment& env, double t);

// Returns the angular velocity of the target frame, expressed in the target
// frame [rad/s]. `Ct` is TargetDcm(cs, env, t).
Vec3 TargetRate(const ControllerSettings& cs, const Environment& env, double t,
                const Mat3& Ct);

// Computes the wheel torque command for the current state at time t.
ControlOutput ComputeControl(const ControllerSettings& cs, const Spacecraft& sc,
                             const Environment& env, const AttitudeState& state,
                             double t);

}  // namespace satsim

#endif  // SATSIM_ATTITUDE_CONTROLLER_H_
