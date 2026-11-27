// (Part 2, attitude) Simple orbit and Sun model for the attitude simulator.
// Later this should be replaced by the RK4 orbit propagator.
//
// The orbit is a circular two-body orbit evaluated in closed form (no
// numerical integration), which is all the attitude simulation needs. A
// numerical propagator (J2, drag, ...) can replace CircularOrbit later as long
// as it provides the same StateAt(t) function.
//
// The Sun direction is held fixed in inertial space (fine for runs of hours).

#ifndef SATSIM_ATTITUDE_CIRCULAR_ORBIT_H_
#define SATSIM_ATTITUDE_CIRCULAR_ORBIT_H_

#include "satsim/linalg.h"
#include "satsim/orbit_state.h"

namespace satsim {

// Circular orbit. Position at time t is
//   r(t) = R * (cos(u) P + sin(u) Q),  u = u0 + n t
// where P points to the ascending node, Q is 90 deg ahead in the orbit plane,
// u is the argument of latitude and n is the mean motion.
class CircularOrbit {
 public:
  // Creates an orbit from altitude [km], inclination [deg], RAAN [deg] and
  // starting argument of latitude [deg].
  CircularOrbit(double altitude_km, double inclination_deg, double raan_deg,
                double arg_latitude0_deg);

  // Returns the inertial position [m] and velocity [m/s] at time t [s].
  OrbitState StateAt(double t) const;

  double radius() const { return radius_; }
  double mean_motion() const { return mean_motion_; }

 private:
  double radius_;         // Orbit radius [m].
  double mean_motion_;    // Angular rate n [rad/s].
  double arg_latitude0_;  // Argument of latitude at t = 0 [rad].
  Vec3 p_hat_;            // Unit vector to the ascending node (inertial).
  Vec3 q_hat_;            // In-plane unit vector 90 deg ahead of P.
};

// Returns the unit vector toward the Sun from right ascension and
// declination [deg].
Vec3 SunDirection(double right_ascension_deg, double declination_deg);

// Everything outside the spacecraft that the simulation needs.
struct Environment {
  CircularOrbit orbit{550.0, 97.5, 280.0, 0.0};
  Vec3 sun_dir = SunDirection(250.0, -22.0);
};

}  // namespace satsim

#endif  // SATSIM_ATTITUDE_CIRCULAR_ORBIT_H_
