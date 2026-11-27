// Numerical orbit propagation with 4th-order Runge-Kutta.
//
// State x = [r; v] in an inertial frame. Equations of motion:
//   r_dot = v
//   v_dot = a(r)      (gravity acceleration from the force model below)
//
// Force model:
//   * point-mass (two-body) gravity: a = -mu r / |r|^3
//   * optional J2 (Earth oblateness): the main perturbation in low orbit; it
//     makes the orbit plane precess (RAAN drift) by several degrees per day.
// Not modelled yet: drag, Sun/Moon gravity, solar radiation pressure, higher
// gravity harmonics (roadmap Phase 3).

#ifndef SATSIM_PROPAGATOR_H_
#define SATSIM_PROPAGATOR_H_

#include "satsim/linalg.h"
#include "satsim/orbit_state.h"

namespace satsim {

struct ForceModel {
  bool j2 = true;  // Include Earth oblateness.
};

// Returns the gravitational acceleration [m/s^2] at inertial position `r`.
Vec3 GravityAcceleration(const Vec3& r, const ForceModel& model);

// Returns the specific mechanical energy [J/kg] (kinetic + potential, including
// J2 if enabled). Constant for this force model, so a good accuracy check.
double SpecificEnergy(const OrbitState& s, const ForceModel& model);

// Returns the time derivative of the state.
OrbitState StateDerivative(const OrbitState& s, const ForceModel& model);

// Advances the state by `dt` seconds with one classic RK4 step.
OrbitState Rk4Step(const OrbitState& s, double dt, const ForceModel& model);

}  // namespace satsim

#endif  // SATSIM_PROPAGATOR_H_
