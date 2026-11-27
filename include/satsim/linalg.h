// Minimal 3D linear algebra used by the simulator: 3-vectors, 3x3 matrices,
// attitude quaternions, Euler angles and TRIAD. Standard library only.
//
// Conventions (used everywhere in this project):
//   * SI units, angles in radians internally.
//   * A DCM "C" maps inertial-frame vectors into the body frame:
//       v_body = C * v_inertial
//   * Quaternion q = [v; s] has the scalar part LAST and represents the same
//     inertial -> body rotation as C.
//   * Euler 3-2-1 sequence: yaw (about z), then pitch (about y), then roll
//     (about x).
//
// Naming note: single-letter math symbols (C, I, R, ...) keep their
// capitalisation so the code reads like the reference equations.

#ifndef SATSIM_LINALG_H_
#define SATSIM_LINALG_H_

#include <cmath>

#include "satsim/constants.h"

namespace satsim {

inline double DegToRad(double deg) { return deg * kPi / 180.0; }
inline double RadToDeg(double rad) { return rad * 180.0 / kPi; }

// A 3-component column vector.
struct Vec3 {
  double e[3] = {0.0, 0.0, 0.0};

  Vec3() = default;
  Vec3(double x, double y, double z) : e{x, y, z} {}

  double& operator[](int i) { return e[i]; }
  double operator[](int i) const { return e[i]; }
};

inline Vec3 operator+(const Vec3& a, const Vec3& b) {
  return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}
inline Vec3 operator-(const Vec3& a, const Vec3& b) {
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}
inline Vec3 operator-(const Vec3& a) { return {-a[0], -a[1], -a[2]}; }
inline Vec3 operator*(double k, const Vec3& a) {
  return {k * a[0], k * a[1], k * a[2]};
}
inline Vec3 operator*(const Vec3& a, double k) { return k * a; }
inline Vec3 operator/(const Vec3& a, double k) {
  return {a[0] / k, a[1] / k, a[2] / k};
}
inline Vec3& operator+=(Vec3& a, const Vec3& b) { return a = a + b; }

inline double Dot(const Vec3& a, const Vec3& b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline Vec3 Cross(const Vec3& a, const Vec3& b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}

inline double Norm(const Vec3& a) { return std::sqrt(Dot(a, a)); }

// Returns the unit vector along `a`, or the zero vector if `a` is ~zero.
inline Vec3 Normalized(const Vec3& a) {
  const double n = Norm(a);
  return n > 1e-12 ? a / n : Vec3{};
}

// A 3x3 matrix stored row-major. Access with M(row, col).
struct Mat3 {
  double m[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};

  double& operator()(int r, int c) { return m[r][c]; }
  double operator()(int r, int c) const { return m[r][c]; }

  static Mat3 Identity() { return Diagonal(1, 1, 1); }

  static Mat3 Diagonal(double a, double b, double c) {
    Mat3 M;
    M(0, 0) = a;
    M(1, 1) = b;
    M(2, 2) = c;
    return M;
  }

  // Returns the matrix whose columns are c0, c1, c2.
  static Mat3 FromColumns(const Vec3& c0, const Vec3& c1, const Vec3& c2) {
    Mat3 M;
    for (int i = 0; i < 3; ++i) {
      M(i, 0) = c0[i];
      M(i, 1) = c1[i];
      M(i, 2) = c2[i];
    }
    return M;
  }
};

Mat3 operator+(const Mat3& A, const Mat3& B);
Mat3 operator-(const Mat3& A, const Mat3& B);
Mat3 operator*(double k, const Mat3& A);
// Matrix product A * B.
Mat3 operator*(const Mat3& A, const Mat3& B);

// Matrix-vector product A * x.
inline Vec3 operator*(const Mat3& A, const Vec3& x) {
  return {A(0, 0) * x[0] + A(0, 1) * x[1] + A(0, 2) * x[2],
          A(1, 0) * x[0] + A(1, 1) * x[1] + A(1, 2) * x[2],
          A(2, 0) * x[0] + A(2, 1) * x[1] + A(2, 2) * x[2]};
}

Mat3 Transpose(const Mat3& A);
double Determinant(const Mat3& A);

// Returns the inverse via the adjugate formula. `A` must be invertible.
Mat3 Inverse(const Mat3& A);

// Returns the cross-product matrix: Skew(a) * b == Cross(a, b).
Mat3 Skew(const Vec3& a);

// Returns the outer product a * b^T.
Mat3 Outer(const Vec3& a, const Vec3& b);

// Attitude quaternion, scalar LAST: q = [v; s] with
//   v = rotation axis * sin(angle/2),  s = cos(angle/2).
// Represents the inertial -> body rotation (same as the DCM C).
struct Quat {
  Vec3 v;          // Vector part (q1, q2, q3).
  double s = 1.0;  // Scalar part (q4); default is the identity rotation.
};

inline Quat Normalized(const Quat& q) {
  const double n = std::sqrt(Dot(q.v, q.v) + q.s * q.s);
  return {q.v / n, q.s / n};
}

// Quaternion -> DCM:  C = (s^2 - v.v) I + 2 v v^T - 2 s [v x].
Mat3 QuatToDcm(const Quat& q);

// DCM -> quaternion (Shepperd's method, numerically stable).
Quat DcmToQuat(const Mat3& C);

// Returns dq/dt for body angular velocity `w`:
//   v_dot = 1/2 (s w + v x w),   s_dot = -1/2 v . w
inline Quat QuatDerivative(const Quat& q, const Vec3& w) {
  return {0.5 * (q.s * w + Cross(q.v, w)), -0.5 * Dot(q.v, w)};
}

// Returns the rotation angle (0..pi) represented by `q`.
double RotationAngle(const Quat& q);

// Euler 3-2-1 angles -> DCM.  C = R1(roll) * R2(pitch) * R3(yaw).
Mat3 Euler321ToDcm(double yaw, double pitch, double roll);

// DCM -> Euler 3-2-1 angles, returned as {yaw, pitch, roll}.
Vec3 DcmToEuler321(const Mat3& C);

// TRIAD: returns the inertial -> body DCM that
//   * aligns `primary_body` exactly with `primary_inertial`, and
//   * aligns `secondary_body` with `secondary_inertial` as closely as possible.
Mat3 Triad(const Vec3& primary_body, const Vec3& secondary_body,
           const Vec3& primary_inertial, const Vec3& secondary_inertial);

}  // namespace satsim

#endif  // SATSIM_LINALG_H_
