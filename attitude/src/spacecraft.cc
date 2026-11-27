#include "attitude/spacecraft.h"

#include <algorithm>
#include <cmath>

namespace satsim {
namespace {

// Returns the rotation from a panel's own frame into the body frame
// (rotation about x by -cant).
Mat3 PanelRotation(const SpacecraftGeometry& g) {
  const double a = -DegToRad(g.panel_cant_deg);
  const double c = std::cos(a), s = std::sin(a);
  Mat3 R = Mat3::Identity();
  R(1, 1) = c;
  R(1, 2) = -s;
  R(2, 1) = s;
  R(2, 2) = c;
  return R;
}

}  // namespace

Mat3 InertiaFromGeometry(const SpacecraftGeometry& g) {
  const double bx = g.bus_size[0], by = g.bus_size[1], bz = g.bus_size[2];
  const double L = g.panel_length, W = g.panel_width, T = g.panel_thickness;
  const double mp = g.panel_mass;
  const double bus_mass = std::max(g.total_mass - 2.0 * mp, 0.1);

  // Solid box about its own centre.
  const Mat3 I_bus =
      (bus_mass / 12.0) *
      Mat3::Diagonal(by * by + bz * bz, bx * bx + bz * bz, bx * bx + by * by);

  // One plate about its own centre, in its own frame (L along x, T along y,
  // W along z).
  const Mat3 I_plate =
      (mp / 12.0) * Mat3::Diagonal(T * T + W * W, L * L + W * W, L * L + T * T);

  // Rotate the plate into body axes, then shift it out to distance xc along x
  // (parallel-axis theorem; an offset along x adds m*xc^2 to Iyy and Izz).
  const Mat3 R = PanelRotation(g);
  const double xc = bx / 2.0 + g.panel_gap + L / 2.0;
  const Mat3 I_panel_body =
      R * I_plate * Transpose(R) + (mp * xc * xc) * Mat3::Diagonal(0, 1, 1);

  // Two identical panels at +xc and -xc.
  return I_bus + 2.0 * I_panel_body;
}

Spacecraft::Spacecraft(const Mat3& inertia, const ReactionWheels& wheels)
    : wheels_(wheels) {
  set_inertia(inertia);
}

void Spacecraft::set_inertia(const Mat3& inertia) {
  inertia_ = inertia;
  inertia_inv_ = Inverse(inertia);
}

}  // namespace satsim
