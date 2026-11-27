#include "attitude/controller.h"

#include <algorithm>
#include <cmath>

#include "satsim/orbit_state.h"

namespace satsim {

Vec3 TargetDirection(Target target, const Environment& env, const Vec3& r,
                     const Vec3& v) {
  switch (target) {
    case Target::kSun:
      return env.sun_dir;
    case Target::kNadir:
      return -Normalized(r);
    case Target::kZenith:
      return Normalized(r);
    case Target::kOrbitNormal:
      return Normalized(Cross(r, v));
    case Target::kVelocity:
      return Normalized(v);
  }
  return {};
}

Mat3 TargetDcm(const ControllerSettings& cs, const Environment& env, double t) {
  if (cs.mode == ControlMode::kHoldAttitude) return QuatToDcm(cs.hold_attitude);
  const OrbitState s = env.orbit.StateAt(t);
  return Triad(cs.primary_body_axis, cs.secondary_body_axis,
               TargetDirection(cs.primary_target, env, s.r, s.v),
               TargetDirection(cs.secondary_target, env, s.r, s.v));
}

Vec3 TargetRate(const ControllerSettings& cs, const Environment& env, double t,
                const Mat3& Ct) {
  // A held attitude does not move.
  if (cs.mode != ControlMode::kPointing) return {};
  // Central difference on the target DCM:
  //   Ct_dot = -[w x] Ct  =>  [w x] = -Ct_dot Ct^T
  const double h = 0.5;  // Half-width of the difference [s].
  const Mat3 Ct_dot = (1.0 / (2.0 * h)) *
                      (TargetDcm(cs, env, t + h) - TargetDcm(cs, env, t - h));
  const Mat3 W = -1.0 * (Ct_dot * Transpose(Ct));
  // Pull the vector out of the (approximately) skew-symmetric matrix.
  return {0.5 * (W(2, 1) - W(1, 2)), 0.5 * (W(0, 2) - W(2, 0)),
          0.5 * (W(1, 0) - W(0, 1))};
}

ControlOutput ComputeControl(const ControllerSettings& cs, const Spacecraft& sc,
                             const Environment& env, const AttitudeState& state,
                             double t) {
  ControlOutput out;
  if (cs.mode == ControlMode::kOff) return out;

  const Vec3& w = state.omega;
  const double wn = cs.natural_freq, zeta = cs.damping;
  Vec3 desired_accel;

  if (cs.mode == ControlMode::kDetumble) {
    desired_accel = (-2.0 * zeta * wn) * w;  // Rate damping only.
  } else {
    const Mat3 C = QuatToDcm(state.q);      // Inertial -> body (actual).
    const Mat3 Ct = TargetDcm(cs, env, t);  // Inertial -> target (desired).
    const Mat3 Ce = C * Transpose(Ct);      // Target -> body (the error).
    Quat qe = DcmToQuat(Ce);
    if (qe.s < 0) qe = {-qe.v, -qe.s};  // Take the short way around.

    const Vec3 rate_error = w - Ce * TargetRate(cs, env, t, Ct);
    desired_accel = (-2.0 * wn * wn) * qe.v - (2.0 * zeta * wn) * rate_error;

    out.has_pointing_error = true;
    out.pointing_error_deg = RadToDeg(RotationAngle(qe));
  }

  // Torque the body needs, optionally cancelling gyroscopic coupling.
  Vec3 body_torque = sc.inertia() * desired_accel;
  if (cs.gyro_compensation) {
    const Vec3 wheel_momentum = sc.wheels().inertia * state.wheel_speed;
    body_torque += Cross(w, sc.inertia() * w + wheel_momentum);
  }

  // Wheels push back on the body, so command the opposite torque, then apply
  // limits.
  Vec3 u = -body_torque;
  const ReactionWheels& wheels = sc.wheels();
  for (int i = 0; i < 3; ++i) {
    u[i] = std::clamp(u[i], -wheels.max_torque, wheels.max_torque);
    // A wheel at its speed limit cannot be spun up any further.
    if (std::fabs(state.wheel_speed[i]) >= wheels.max_speed &&
        u[i] * state.wheel_speed[i] > 0) {
      u[i] = 0.0;
    }
  }
  out.wheel_torque = u;
  return out;
}

}  // namespace satsim
