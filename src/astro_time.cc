#include "satsim/astro_time.h"

#include <cmath>
#include <cstdio>
#include <string>

#include "satsim/constants.h"

namespace satsim {

double JulianDate(int year, int month, int day, int hour, int minute,
                  double second) {
  return 367.0 * year -
         std::floor(7.0 * (year + std::floor((month + 9) / 12.0)) * 0.25) +
         std::floor(275.0 * month / 9.0) + day + 1721013.5 +
         ((second / 60.0 + minute) / 60.0 + hour) / 24.0;
}

double JulianDateFromTleEpoch(int two_digit_year, double day_of_year) {
  const int year =
      two_digit_year < 57 ? 2000 + two_digit_year : 1900 + two_digit_year;
  return JulianDate(year, 1, 1) + day_of_year - 1.0;
}

std::string JulianDateToString(double jd) {
  // Standard algorithm (Meeus, Astronomical Algorithms, ch. 7).
  const double z = std::floor(jd + 0.5);
  const double f = jd + 0.5 - z;
  const double alpha = std::floor((z - 1867216.25) / 36524.25);
  const double a = z + 1 + alpha - std::floor(alpha / 4);
  const double b = a + 1524;
  const double c = std::floor((b - 122.1) / 365.25);
  const double d = std::floor(365.25 * c);
  const double e = std::floor((b - d) / 30.6001);
  const int day = static_cast<int>(b - d - std::floor(30.6001 * e));
  const int month = static_cast<int>(e < 14 ? e - 1 : e - 13);
  const int year = static_cast<int>(month > 2 ? c - 4716 : c - 4715);

  // Milliseconds into the day; clamp so we never print 24:00:00.000.
  long ms = std::lround(f * kSecondsPerDay * 1000.0);
  if (ms >= 86400000L) ms = 86399999L;
  const long secs = ms / 1000;
  char buf[80];
  std::snprintf(buf, sizeof buf, "%04d-%02d-%02d %02ld:%02ld:%02ld.%03ld UTC",
                year, month, day, secs / 3600, (secs / 60) % 60, secs % 60,
                ms % 1000);
  return buf;
}

double Gmst(double jd) {
  const double T = (jd - kJ2000) / 36525.0;  // Julian centuries since J2000.
  const double seconds = 67310.54841 +
                         (876600.0 * 3600.0 + 8640184.812866) * T +
                         0.093104 * T * T - 6.2e-6 * T * T * T;
  const double angle =
      std::fmod(seconds * (2.0 * kPi / kSecondsPerDay), 2.0 * kPi);
  return angle < 0 ? angle + 2.0 * kPi : angle;
}

}  // namespace satsim
