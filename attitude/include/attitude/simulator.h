// Rigid-body attitude dynamics with reaction wheels, integrated with RK4.
//
// State:  attitude quaternion q, body rate w, wheel speeds Omega.
//
// Equations of motion (body frame):
//   q_dot     = 1/2 Xi(q) w                             (quaternion kinematics)
//   I w_dot   = -w x (I w + h_w) - u + tau_disturbance  (Euler + wheels)
//   Omega_dot = u / I_wheel,   h_w = I_wheel * Omega    (wheel spin-up)
// where u is the wheel motor torque (the body feels -u).
//
// The controller runs once per step and its torque is held constant over the
// step (zero-order hold), like a real flight computer.

#ifndef SATSIM_ATTITUDE_SIMULATOR_H_
#define SATSIM_ATTITUDE_SIMULATOR_H_

#include "attitude/attitude_state.h"
#include "attitude/circular_orbit.h"
#include "attitude/controller.h"
#include "attitude/spacecraft.h"
#include "satsim/linalg.h"

namespace satsim {

// External torques acting on the body.
struct Disturbances {
  Vec3 constant_torque;           // Fixed body-frame torque [N m].
  bool gravity_gradient = false;  // Include gravity-gradient torque.
};

// Everything that defines a scenario apart from the initial state.
struct SimulatorConfig {
  Spacecraft spacecraft;
  Environment environment;
  ControllerSettings control;
  Disturbances disturbances;
};

class Simulator {
 public:
  // Starts the simulation at t = 0 and evaluates the controller once, so
  // last_control() is valid before the first Step().
  Simulator(const SimulatorConfig& config, const AttitudeState& initial_state);

  // Advances the simulation by one step of `dt` seconds.
  void Step(double dt);

  // Returns the total angular momentum (body + wheels) in the inertial frame
  // [N m s]. With no external torque this stays constant, which makes a good
  // sanity check.
  Vec3 AngularMomentumInertial() const;

  const SimulatorConfig& config() const { return config_; }
  const AttitudeState& state() const { return state_; }
  double time() const { return time_; }  // [s]
  // Controller output from the most recent step.
  const ControlOutput& last_control() const { return last_control_; }

 private:
  // Returns the state derivative for wheel torque command `u`.
  AttitudeState Derivative(const AttitudeState& s, double t,
                           const Vec3& u) const;

  // Returns the gravity-gradient torque in the body frame:
  //   3 mu / R^3 * (r_hat x I r_hat).
  Vec3 GravityGradientTorque(const Quat& q, double t) const;

  SimulatorConfig config_;
  AttitudeState state_;
  double time_ = 0.0;
  ControlOutput last_control_;
};

}  // namespace satsim

#endif  // SATSIM_ATTITUDE_SIMULATOR_H_
