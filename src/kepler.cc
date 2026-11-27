#include "satsim/kepler.h"

#include <algorithm>
#include <cmath>

#include "satsim/linalg.h"

namespace satsim {

double WrapTwoPi(double x) {
  x = std::fmod(x, 2.0 * kPi);
  return x < 0 ? x + 2.0 * kPi : x;
}

double SolveKepler(double M, double e) {
  double E = e < 0.8 ? M : kPi;  // Standard starting guess.
  for (int k = 0; k < 50; ++k) {
    const double dE = (E - e * std::sin(E) - M) / (1.0 - e * std::cos(E));
    E -= dE;
    if (std::fabs(dE) < 1e-14) break;
  }
  return E;
}

double TrueFromEccentric(double E, double e) {
  return 2.0 * std::atan2(std::sqrt(1 + e) * std::sin(E / 2),
                          std::sqrt(1 - e) * std::cos(E / 2));
}

double EccentricFromTrue(double nu, double e) {
  return 2.0 * std::atan2(std::sqrt(1 - e) * std::sin(nu / 2),
                          std::sqrt(1 + e) * std::cos(nu / 2));
}

double MeanFromTrue(double nu, double e) {
  const double E = EccentricFromTrue(nu, e);
  return E - e * std::sin(E);
}

OrbitState ElementsToState(const OrbitalElements& el, double mu) {
  const double p = el.a * (1 - el.e * el.e);  // Semi-latus rectum.
  const double cnu = std::cos(el.nu), snu = std::sin(el.nu);

  // Position and velocity in the perifocal frame (x toward perigee, z along
  // the angular momentum).
  const Vec3 r_pf = (p / (1 + el.e * cnu)) * Vec3{cnu, snu, 0};
  const Vec3 v_pf = std::sqrt(mu / p) * Vec3{-snu, el.e + cnu, 0};

  // Rotate perifocal -> inertial:  R3(-raan) * R1(-i) * R3(-argp).
  const double cO = std::cos(el.raan), sO = std::sin(el.raan);
  const double ci = std::cos(el.i), si = std::sin(el.i);
  const double cw = std::cos(el.argp), sw = std::sin(el.argp);
  Mat3 R;
  R(0, 0) = cO * cw - sO * sw * ci;
  R(0, 1) = -cO * sw - sO * cw * ci;
  R(0, 2) = sO * si;
  R(1, 0) = sO * cw + cO * sw * ci;
  R(1, 1) = -sO * sw + cO * cw * ci;
  R(1, 2) = -cO * si;
  R(2, 0) = sw * si;
  R(2, 1) = cw * si;
  R(2, 2) = ci;
  return {R * r_pf, R * v_pf};
}

OrbitalElements StateToElements(const OrbitState& state, double mu) {
  const Vec3& r = state.r;
  const Vec3& v = state.v;
  OrbitalElements el;
  const double r_mag = Norm(r);
  const Vec3 h = Cross(r, v);              // Specific angular momentum.
  const Vec3 n = Cross(Vec3{0, 0, 1}, h);  // Points to the ascending node.
  // Eccentricity vector (points to perigee).
  const Vec3 e_vec = Cross(v, h) / mu - r / r_mag;
  const double energy = 0.5 * Dot(v, v) - mu / r_mag;

  el.a = -mu / (2 * energy);
  el.e = Norm(e_vec);
  el.i = std::acos(std::clamp(h[2] / Norm(h), -1.0, 1.0));

  const bool circular = el.e < 1e-10;
  const bool equatorial = Norm(n) < 1e-10;

  // Node and perigee directions (with fallbacks for the special cases).
  const Vec3 node_dir = equatorial ? Vec3{1, 0, 0} : Normalized(n);
  const Vec3 peri_dir = circular ? node_dir : e_vec / el.e;
  const Vec3 h_hat = Normalized(h);

  el.raan = equatorial ? 0.0 : WrapTwoPi(std::atan2(n[1], n[0]));
  // Signed angles measured in the orbit plane, about h.
  el.argp = circular
                ? 0.0
                : WrapTwoPi(std::atan2(Dot(Cross(node_dir, peri_dir), h_hat),
                                       Dot(node_dir, peri_dir)));
  el.nu =
      WrapTwoPi(std::atan2(Dot(Cross(peri_dir, r), h_hat), Dot(peri_dir, r)));
  return el;
}

}  // namespace satsim
