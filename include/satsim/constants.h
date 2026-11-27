// Physical constants for Earth (SI units).
//
// Values are WGS-84 / EGM-96. Note: the SGP4 model that produced TLEs uses the
// older WGS-72 constants; the difference is far below the accuracy of a TLE.

#ifndef SATSIM_CONSTANTS_H_
#define SATSIM_CONSTANTS_H_

namespace satsim {

constexpr double kPi = 3.14159265358979323846;

// Gravitational parameter GM [m^3/s^2].
constexpr double kEarthMu = 3.986004418e14;
// Equatorial radius [m].
constexpr double kEarthRadius = 6378137.0;
// Ellipsoid flattening [-].
constexpr double kEarthFlattening = 1.0 / 298.257223563;
// Oblateness coefficient J2 [-].
constexpr double kEarthJ2 = 1.08262668e-3;
// Sidereal rotation rate [rad/s].
constexpr double kEarthRotationRate = 7.292115e-5;
constexpr double kSecondsPerDay = 86400.0;

}  // namespace satsim

#endif  // SATSIM_CONSTANTS_H_
