#include "attitude/circular_orbit.h"

#include <cmath>

#include "satsim/constants.h"

namespace satsim {

CircularOrbit::CircularOrbit(double altitude_km, double inclination_deg,
                             double raan_deg, double arg_latitude0_deg)
    : radius_(kEarthRadius + altitude_km * 1e3),
      mean_motion_(std::sqrt(kEarthMu / (radius_ * radius_ * radius_))),
      arg_latitude0_(DegToRad(arg_latitude0_deg)) {
  const double i = DegToRad(inclination_deg);
  const double raan = DegToRad(raan_deg);
  p_hat_ = {std::cos(raan), std::sin(raan), 0.0};
  q_hat_ = {-std::sin(raan) * std::cos(i), std::cos(raan) * std::cos(i),
            std::sin(i)};
}

OrbitState CircularOrbit::StateAt(double t) const {
  const double u = arg_latitude0_ + mean_motion_ * t;
  const double c = std::cos(u), s = std::sin(u);
  return {radius_ * (c * p_hat_ + s * q_hat_),
          (radius_ * mean_motion_) * (-s * p_hat_ + c * q_hat_)};
}

Vec3 SunDirection(double right_ascension_deg, double declination_deg) {
  const double ra = DegToRad(right_ascension_deg);
  const double dec = DegToRad(declination_deg);
  return {std::cos(dec) * std::cos(ra), std::cos(dec) * std::sin(ra),
          std::sin(dec)};
}

}  // namespace satsim
