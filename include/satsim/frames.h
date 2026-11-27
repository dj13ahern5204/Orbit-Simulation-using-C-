// Inertial -> Earth-fixed rotation and latitude/longitude/altitude.
//
// Simplified: Earth-fixed = inertial rotated about z by GMST. This is exactly
// the TEME -> PEF transformation used with TLEs; it ignores polar motion
// (a few metres). Proper ECI/ECEF frames with precession/nutation come later
// (roadmap Phase 3).

#ifndef SATSIM_FRAMES_H_
#define SATSIM_FRAMES_H_

#include "satsim/linalg.h"

namespace satsim {

struct Geodetic {
  double lat = 0;  // Geodetic latitude [rad].
  double lon = 0;  // Longitude [rad], -pi..pi, positive east.
  double alt = 0;  // Height above the WGS-84 ellipsoid [m].
};

// Rotates an inertial position into the Earth-fixed frame at Julian date `jd`.
Vec3 InertialToEarthFixed(const Vec3& r, double jd);

// Converts an Earth-fixed position to geodetic coordinates on the WGS-84
// ellipsoid (iterative).
Geodetic EarthFixedToGeodetic(const Vec3& r);

}  // namespace satsim

#endif  // SATSIM_FRAMES_H_
