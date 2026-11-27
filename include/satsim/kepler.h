// Classical orbital elements <-> position/velocity (two-body).
//
// Elements (angles in radians, distances in metres):
//   a     semi-major axis          e     eccentricity
//   i     inclination              raan  right ascension of ascending node
//   argp  argument of perigee      nu    true anomaly
// Valid for elliptical orbits (0 <= e < 1).
//
// Naming note: M and E (mean and eccentric anomaly) keep their textbook
// capitalisation.

#ifndef SATSIM_KEPLER_H_
#define SATSIM_KEPLER_H_

#include "satsim/constants.h"
#include "satsim/orbit_state.h"

namespace satsim {

struct OrbitalElements {
  double a = 0, e = 0, i = 0, raan = 0, argp = 0, nu = 0;
};

// Wraps an angle into [0, 2*pi).
double WrapTwoPi(double x);

// Solves Kepler's equation M = E - e sin(E) for the eccentric anomaly E
// (Newton's method).
double SolveKepler(double M, double e);

// Anomaly conversions.
double TrueFromEccentric(double E, double e);
double EccentricFromTrue(double nu, double e);
double MeanFromTrue(double nu, double e);

// Converts elements to inertial position [m] and velocity [m/s].
OrbitState ElementsToState(const OrbitalElements& el, double mu = kEarthMu);

// Converts an inertial state to elements.
// Special cases: for a circular orbit argp is set to 0 and nu is measured from
// the ascending node; for an equatorial orbit raan is set to 0.
OrbitalElements StateToElements(const OrbitState& state, double mu = kEarthMu);

}  // namespace satsim

#endif  // SATSIM_KEPLER_H_
