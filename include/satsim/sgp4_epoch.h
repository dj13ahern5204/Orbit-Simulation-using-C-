// Turns a TLE into an accurate position/velocity at its epoch.
//
// Why this is needed: TLE elements are NOT ordinary Keplerian elements. They
// are "mean" elements for the SGP4 model, with Earth-oblateness wiggles
// averaged out. Treating them as Keplerian puts the satellite ~10 km off, and
// because the semi-major axis is then slightly wrong, the error grows by
// ~40 km per orbit.
//
// Fix: evaluate SGP4 once, at the epoch (t = 0), which adds the wiggles back
// and gives the true (osculating) state. Our own RK4 propagator takes it from
// there. At t = 0 all of SGP4's secular/drag/deep-space time terms are zero,
// so only the initialisation, long-period and short-period parts of the model
// are needed.
//
// Reference: Vallado, Crawford, Hujsak & Kelso, "Revisiting Spacetrack Report
// #3", AIAA 2006-6753 (SGP4 equations; variable names in the implementation
// follow that code). Output frame: TEME (the TLE's own quasi-inertial frame).

#ifndef SATSIM_SGP4_EPOCH_H_
#define SATSIM_SGP4_EPOCH_H_

#include "satsim/orbit_state.h"
#include "satsim/tle.h"

namespace satsim {

// SGP4 must use the WGS-72 constants it was fitted with.
namespace wgs72 {
constexpr double kMu = 398600.8;      // [km^3/s^2]
constexpr double kRadius = 6378.135;  // [km]
constexpr double kJ2 = 0.001082616;
constexpr double kJ3 = -0.00000253881;
}  // namespace wgs72

// Returns position [m] and velocity [m/s] (TEME) at the TLE epoch.
OrbitState TleToState(const Tle& tle);

}  // namespace satsim

#endif  // SATSIM_SGP4_EPOCH_H_
