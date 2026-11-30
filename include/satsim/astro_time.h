// Time helpers: Julian dates, TLE epochs, Greenwich sidereal time.
//
// All times are treated as UTC. The small UTC/UT1 difference (< 1 s) is
// ignored, which moves the ground track by at most ~0.5 km.
//
// (Named astro_time.h because time.h is a system header.)

#ifndef SATSIM_ASTRO_TIME_H_
#define SATSIM_ASTRO_TIME_H_

#include <string>

namespace satsim {

// Julian date of 2000-01-01 12:00.
constexpr double kJ2000 = 2451545.0;

// Returns the Julian date of a calendar date/time (valid 1900-2100).
double JulianDate(int year, int month, int day, int hour = 0, int minute = 0,
                  double second = 0.0);

// Returns the Julian date of a TLE epoch: 2-digit year (57-99 -> 19xx,
// 00-56 -> 20xx) and fractional day of year (day 1.0 = Jan 1, 00:00).
double JulianDateFromTleEpoch(int two_digit_year, double day_of_year);

// Formats a Julian date as "YYYY-MM-DD hh:mm:ss.sss UTC".
std::string JulianDateToString(double jd);

// Returns Greenwich Mean Sidereal Time [rad] (IAU-82 model): the angle between
// the inertial x-axis (vernal equinox) and the Greenwich meridian.
double Gmst(double jd);

}  // namespace satsim

#endif  // SATSIM_ASTRO_TIME_H_
