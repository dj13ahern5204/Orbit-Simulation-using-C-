// Physical properties of the spacecraft.
//
//   * SpacecraftGeometry + InertiaFromGeometry(): estimate the inertia tensor
//     of a box-shaped bus with two flat solar panels along +x and -x.
//   * ReactionWheels: one wheel per body axis, with torque and speed limits.
//   * Spacecraft: the inertia tensor (and its cached inverse) plus the wheels.

#ifndef SATSIM_ATTITUDE_SPACECRAFT_H_
#define SATSIM_ATTITUDE_SPACECRAFT_H_

#include "satsim/constants.h"
#include "satsim/linalg.h"

namespace satsim {

// Simple geometric description used to estimate the inertia tensor.
// Body axes: panels extend along +/-x. Before canting, each panel lies in the
// body x-z plane (length along x, width along z, thickness along y), so its
// face normal is +y. The panels are then rotated ("canted") about x.
struct SpacecraftGeometry {
  double total_mass = 150.0;      // Whole spacecraft [kg].
  Vec3 bus_size{1.0, 1.0, 1.4};   // Bus box dimensions x, y, z [m].
  double panel_length = 2.0;      // Along x [m].
  double panel_width = 1.2;       // Along z [m].
  double panel_thickness = 0.03;  // Along y [m].
  double panel_mass = 12.0;       // Each panel [kg].
  double panel_cant_deg = 30.0;   // Panel rotation about x [deg].
  double panel_gap = 0.15;        // Gap between bus face and panel edge [m].
};

// Returns the inertia tensor [kg m^2] about the centre of mass: solid box bus
// plus two thin plates.
Mat3 InertiaFromGeometry(const SpacecraftGeometry& g);

// One reaction wheel on each body axis (x, y, z).
struct ReactionWheels {
  double inertia = 0.05;                         // Wheel spin inertia [kg m^2].
  double max_torque = 0.5;                       // Motor torque limit [N m].
  double max_speed = 6000.0 * 2.0 * kPi / 60.0;  // Speed limit [rad/s].
};

// Rigid body with reaction wheels. Keeps the inverse inertia in sync with the
// inertia (it is used on every derivative call).
class Spacecraft {
 public:
  Spacecraft() = default;
  explicit Spacecraft(const Mat3& inertia,
                      const ReactionWheels& wheels = ReactionWheels{});

  const Mat3& inertia() const { return inertia_; }
  const Mat3& inertia_inv() const { return inertia_inv_; }
  const ReactionWheels& wheels() const { return wheels_; }

  // Sets the body inertia tensor [kg m^2] and recomputes its inverse.
  void set_inertia(const Mat3& inertia);
  void set_wheels(const ReactionWheels& wheels) { wheels_ = wheels; }

 private:
  Mat3 inertia_ = Mat3::Identity();
  Mat3 inertia_inv_ = Mat3::Identity();
  ReactionWheels wheels_;
};

}  // namespace satsim

#endif  // SATSIM_ATTITUDE_SPACECRAFT_H_
