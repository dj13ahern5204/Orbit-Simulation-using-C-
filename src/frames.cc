#include "satsim/frames.h"

#include <cmath>

#include "satsim/astro_time.h"
#include "satsim/constants.h"

namespace satsim {

Vec3 InertialToEarthFixed(const Vec3& r, double jd) {
  const double theta = Gmst(jd);
  const double c = std::cos(theta), s = std::sin(theta);
  return {c * r[0] + s * r[1], -s * r[0] + c * r[1], r[2]};
}

Geodetic EarthFixedToGeodetic(const Vec3& r) {
  const double a = kEarthRadius;
  // Eccentricity squared.
  const double e2 = kEarthFlattening * (2.0 - kEarthFlattening);
  // Distance from the spin axis.
  const double p = std::sqrt(r[0] * r[0] + r[1] * r[1]);

  Geodetic g;
  g.lon = std::atan2(r[1], r[0]);
  g.lat = std::atan2(r[2], p * (1.0 - e2));  // First guess.
  for (int k = 0; k < 10; ++k) {
    const double s = std::sin(g.lat);
    // Prime-vertical radius of curvature.
    const double N = a / std::sqrt(1.0 - e2 * s * s);
    g.lat = std::atan2(r[2] + e2 * N * s, p);
  }
  const double s = std::sin(g.lat), c = std::cos(g.lat);
  // This form of the height works at all latitudes.
  g.alt = p * c + r[2] * s - a * std::sqrt(1.0 - e2 * s * s);
  return g;
}

}  // namespace satsim
