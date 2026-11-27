#include "satsim/sgp4_epoch.h"

#include <algorithm>
#include <cmath>

#include "satsim/constants.h"
#include "satsim/linalg.h"

namespace satsim {

OrbitState TleToState(const Tle& tle) {
  using wgs72::kJ2;
  using wgs72::kJ3;
  using wgs72::kMu;
  using wgs72::kRadius;
  // SGP4 works in Earth radii and minutes. xke = sqrt(mu) in those units.
  const double xke = 60.0 / std::sqrt(kRadius * kRadius * kRadius / kMu);
  const double j3oj2 = kJ3 / kJ2;
  const double x2o3 = 2.0 / 3.0;

  // ---- Elements from the TLE -----------------------------------------------
  const double ecco = tle.eccentricity;
  const double inclo = DegToRad(tle.inclination_deg);
  const double nodeo = DegToRad(tle.raan_deg);
  const double argpo = DegToRad(tle.arg_perigee_deg);
  const double mo = DegToRad(tle.mean_anomaly_deg);
  // Kozai mean motion [rad/min].
  const double no_kozai = tle.mean_motion_rev_per_day * 2.0 * kPi / 1440.0;

  const double cosio = std::cos(inclo), sinio = std::sin(inclo);
  const double cosio2 = cosio * cosio;
  const double omeosq = 1.0 - ecco * ecco;
  const double rteosq = std::sqrt(omeosq);

  // ---- Recover the Brouwer mean motion and semi-major axis ("un-Kozai") ----
  const double ak = std::pow(xke / no_kozai, x2o3);
  const double d1 = 0.75 * kJ2 * (3.0 * cosio2 - 1.0) / (rteosq * omeosq);
  double del = d1 / (ak * ak);
  const double adel =
      ak * (1.0 - del * del - del * (1.0 / 3.0 + 134.0 * del * del / 81.0));
  del = d1 / (adel * adel);
  const double nm = no_kozai / (1.0 + del);    // Mean motion [rad/min].
  const double am = std::pow(xke / nm, x2o3);  // Semi-major axis [Earth radii].

  // ---- Long-period periodic terms (from J3) --------------------------------
  const double aycof = -0.5 * j3oj2 * sinio;
  const double denom = std::fabs(cosio + 1.0) > 1.5e-12 ? 1.0 + cosio : 1.5e-12;
  const double xlcof = -0.25 * j3oj2 * sinio * (3.0 + 5.0 * cosio) / denom;

  const double axnl = ecco * std::cos(argpo);
  double temp = 1.0 / (am * (1.0 - ecco * ecco));
  const double aynl = ecco * std::sin(argpo) + temp * aycof;
  const double xl = mo + argpo + nodeo + temp * xlcof * axnl;

  // ---- Solve Kepler's equation for the modified eccentric anomaly ----------
  const double u = std::fmod(xl - nodeo, 2.0 * kPi);
  double eo1 = u, sineo1 = 0, coseo1 = 0;
  for (int k = 0; k < 10; ++k) {
    sineo1 = std::sin(eo1);
    coseo1 = std::cos(eo1);
    double step = (u - aynl * coseo1 + axnl * sineo1 - eo1) /
                  (1.0 - coseo1 * axnl - sineo1 * aynl);
    step = std::clamp(step, -0.95, 0.95);
    eo1 += step;
    if (std::fabs(step) < 1e-12) break;
  }
  sineo1 = std::sin(eo1);
  coseo1 = std::cos(eo1);

  // ---- Short-period periodic terms (from J2) -------------------------------
  const double ecose = axnl * coseo1 + aynl * sineo1;
  const double esine = axnl * sineo1 - aynl * coseo1;
  const double el2 = axnl * axnl + aynl * aynl;
  const double pl = am * (1.0 - el2);
  const double rl = am * (1.0 - ecose);
  const double rdotl = std::sqrt(am) * esine / rl;
  const double rvdotl = std::sqrt(pl) / rl;
  const double betal = std::sqrt(1.0 - el2);
  temp = esine / (1.0 + betal);
  const double sinu = am / rl * (sineo1 - aynl - axnl * temp);
  const double cosu = am / rl * (coseo1 - axnl + aynl * temp);
  double su = std::atan2(sinu, cosu);
  const double sin2u = 2.0 * cosu * sinu;
  const double cos2u = 1.0 - 2.0 * sinu * sinu;

  const double con41 = 3.0 * cosio2 - 1.0;
  const double x1mth2 = 1.0 - cosio2;
  const double x7thm1 = 7.0 * cosio2 - 1.0;
  temp = 1.0 / pl;
  const double temp1 = 0.5 * kJ2 * temp;
  const double temp2 = temp1 * temp;

  const double mrt =
      rl * (1.0 - 1.5 * temp2 * betal * con41) + 0.5 * temp1 * x1mth2 * cos2u;
  su -= 0.25 * temp2 * x7thm1 * sin2u;
  const double xnode = nodeo + 1.5 * temp2 * cosio * sin2u;
  const double xinc = inclo + 1.5 * temp2 * cosio * sinio * cos2u;
  const double mvt = rdotl - nm * temp1 * x1mth2 * sin2u / xke;
  const double rvdot =
      rvdotl + nm * temp1 * (x1mth2 * cos2u + 1.5 * con41) / xke;

  // ---- Orientation vectors and final position/velocity ---------------------
  const double sinsu = std::sin(su), cossu = std::cos(su);
  const double snod = std::sin(xnode), cnod = std::cos(xnode);
  const double sini = std::sin(xinc), cosi = std::cos(xinc);
  const double xmx = -snod * cosi, xmy = cnod * cosi;
  // Radial (U) and along-track (V) unit vectors.
  const Vec3 U{xmx * sinsu + cnod * cossu, xmy * sinsu + snod * cossu,
               sini * sinsu};
  const Vec3 V{xmx * cossu - cnod * sinsu, xmy * cossu - snod * sinsu,
               sini * cossu};

  const double km_per_er = kRadius;
  const double km_per_sec = kRadius * xke / 60.0;  // Velocity unit conversion.
  return {(mrt * km_per_er * 1e3) * U,             // [m]
          (km_per_sec * 1e3) * (mvt * U + rvdot * V)};  // [m/s]
}

}  // namespace satsim
