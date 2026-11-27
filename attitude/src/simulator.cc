#include "attitude/simulator.h"

#include "satsim/constants.h"
#include "satsim/orbit_state.h"

namespace satsim {

Simulator::Simulator(const SimulatorConfig& config,
                     const AttitudeState& initial_state)
    : config_(config), state_(initial_state) {
  last_control_ = ComputeControl(config_.control, config_.spacecraft,
                                 config_.environment, state_, time_);
}

void Simulator::Step(double dt) {
  last_control_ = ComputeControl(config_.control, config_.spacecraft,
                                 config_.environment, state_, time_);
  const Vec3 u = last_control_.wheel_torque;

  // Classic 4th-order Runge-Kutta.
  const AttitudeState k1 = Derivative(state_, time_, u);
  const AttitudeState k2 =
      Derivative(state_ + (0.5 * dt) * k1, time_ + 0.5 * dt, u);
  const AttitudeState k3 =
      Derivative(state_ + (0.5 * dt) * k2, time_ + 0.5 * dt, u);
  const AttitudeState k4 = Derivative(state_ + dt * k3, time_ + dt, u);
  state_ = state_ + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);

  state_.q = Normalized(state_.q);  // Remove numerical drift from unit length.
  time_ += dt;
}

AttitudeState Simulator::Derivative(const AttitudeState& s, double t,
                                    const Vec3& u) const {
  const Spacecraft& sc = config_.spacecraft;
  const Mat3& I = sc.inertia();
  const double I_w = sc.wheels().inertia;
  const Vec3 wheel_momentum = I_w * s.wheel_speed;

  const Vec3 torque =
      -u + config_.disturbances.constant_torque + GravityGradientTorque(s.q, t);
  const Vec3 omega_dot =
      sc.inertia_inv() *
      (torque - Cross(s.omega, I * s.omega + wheel_momentum));

  AttitudeState d;
  d.q = QuatDerivative(s.q, s.omega);
  d.omega = omega_dot;
  d.wheel_speed = u / I_w;
  return d;
}

Vec3 Simulator::GravityGradientTorque(const Quat& q, double t) const {
  if (!config_.disturbances.gravity_gradient) return {};
  const OrbitState orbit_state = config_.environment.orbit.StateAt(t);
  const Vec3 r_body = QuatToDcm(q) * orbit_state.r;
  const double R = Norm(r_body);
  const Vec3 r_hat = r_body / R;
  return (3.0 * kEarthMu / (R * R * R)) *
         Cross(r_hat, config_.spacecraft.inertia() * r_hat);
}

Vec3 Simulator::AngularMomentumInertial() const {
  const Spacecraft& sc = config_.spacecraft;
  const Vec3 h_body =
      sc.inertia() * state_.omega + sc.wheels().inertia * state_.wheel_speed;
  return Transpose(QuatToDcm(state_.q)) * h_body;
}

}  // namespace satsim
