// Attitude state of a spacecraft with three reaction wheels.

#ifndef SATSIM_ATTITUDE_ATTITUDE_STATE_H_
#define SATSIM_ATTITUDE_ATTITUDE_STATE_H_

#include "satsim/linalg.h"

namespace satsim {

struct AttitudeState {
  Quat q;            // Attitude, inertial -> body.
  Vec3 omega;        // Body angular velocity [rad/s].
  Vec3 wheel_speed;  // Wheel spin rates [rad/s].
};

// Element-wise arithmetic, used only by the RK4 update.
inline AttitudeState operator+(const AttitudeState& a, const AttitudeState& b) {
  return {{a.q.v + b.q.v, a.q.s + b.q.s},
          a.omega + b.omega,
          a.wheel_speed + b.wheel_speed};
}
inline AttitudeState operator*(double k, const AttitudeState& a) {
  return {{k * a.q.v, k * a.q.s}, k * a.omega, k * a.wheel_speed};
}

}  // namespace satsim

#endif  // SATSIM_ATTITUDE_ATTITUDE_STATE_H_
