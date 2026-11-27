// Cartesian orbit state: inertial position and velocity.

#ifndef SATSIM_ORBIT_STATE_H_
#define SATSIM_ORBIT_STATE_H_

#include "satsim/linalg.h"

namespace satsim {

struct OrbitState {
  Vec3 r;  // Position [m].
  Vec3 v;  // Velocity [m/s].
};

// Element-wise arithmetic, used by the RK4 update.
inline OrbitState operator+(const OrbitState& a, const OrbitState& b) {
  return {a.r + b.r, a.v + b.v};
}
inline OrbitState operator*(double k, const OrbitState& a) {
  return {k * a.r, k * a.v};
}

}  // namespace satsim

#endif  // SATSIM_ORBIT_STATE_H_
