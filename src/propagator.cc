#include "satsim/propagator.h"

#include <cmath>

#include "satsim/constants.h"

namespace satsim {

Vec3 GravityAcceleration(const Vec3& r, const ForceModel& model) {
  const double r2 = Dot(r, r);
  const double r_mag = std::sqrt(r2);
  Vec3 a = (-kEarthMu / (r2 * r_mag)) * r;  // Two-body.

  if (model.j2) {
    // J2 term (z = Earth's spin axis):
    //   k = 1.5 J2 mu Re^2 / r^5
    //   a_x = -k x (1 - 5 z^2/r^2),  a_y = -k y (1 - 5 z^2/r^2),
    //   a_z = -k z (3 - 5 z^2/r^2)
    const double zr2 = r[2] * r[2] / r2;
    const double k = 1.5 * kEarthJ2 * kEarthMu * kEarthRadius * kEarthRadius /
                     (r2 * r2 * r_mag);
    a += Vec3{-k * r[0] * (1.0 - 5.0 * zr2), -k * r[1] * (1.0 - 5.0 * zr2),
              -k * r[2] * (3.0 - 5.0 * zr2)};
  }
  return a;
}

double SpecificEnergy(const OrbitState& s, const ForceModel& model) {
  const double r_mag = Norm(s.r);
  double potential = -kEarthMu / r_mag;
  if (model.j2) {
    const double sin_lat2 = s.r[2] * s.r[2] / (r_mag * r_mag);
    potential += kEarthMu * kEarthJ2 * kEarthRadius * kEarthRadius /
                 (r_mag * r_mag * r_mag) * 0.5 * (3.0 * sin_lat2 - 1.0);
  }
  return 0.5 * Dot(s.v, s.v) + potential;
}

OrbitState StateDerivative(const OrbitState& s, const ForceModel& model) {
  return {s.v, GravityAcceleration(s.r, model)};
}

OrbitState Rk4Step(const OrbitState& s, double dt, const ForceModel& model) {
  const OrbitState k1 = StateDerivative(s, model);
  const OrbitState k2 = StateDerivative(s + (0.5 * dt) * k1, model);
  const OrbitState k3 = StateDerivative(s + (0.5 * dt) * k2, model);
  const OrbitState k4 = StateDerivative(s + dt * k3, model);
  return s + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
}

}  // namespace satsim
