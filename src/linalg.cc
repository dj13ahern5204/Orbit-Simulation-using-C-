#include "satsim/linalg.h"

#include <algorithm>
#include <cmath>

namespace satsim {

Mat3 operator+(const Mat3& A, const Mat3& B) {
  Mat3 R;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      R(i, j) = A(i, j) + B(i, j);
    }
  }
  return R;
}

Mat3 operator-(const Mat3& A, const Mat3& B) {
  Mat3 R;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      R(i, j) = A(i, j) - B(i, j);
    }
  }
  return R;
}

Mat3 operator*(double k, const Mat3& A) {
  Mat3 R;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      R(i, j) = k * A(i, j);
    }
  }
  return R;
}

Mat3 operator*(const Mat3& A, const Mat3& B) {
  Mat3 R;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      R(i, j) = A(i, 0) * B(0, j) + A(i, 1) * B(1, j) + A(i, 2) * B(2, j);
    }
  }
  return R;
}

Mat3 Transpose(const Mat3& A) {
  Mat3 R;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      R(i, j) = A(j, i);
    }
  }
  return R;
}

double Determinant(const Mat3& A) {
  return A(0, 0) * (A(1, 1) * A(2, 2) - A(1, 2) * A(2, 1)) -
         A(0, 1) * (A(1, 0) * A(2, 2) - A(1, 2) * A(2, 0)) +
         A(0, 2) * (A(1, 0) * A(2, 1) - A(1, 1) * A(2, 0));
}

Mat3 Inverse(const Mat3& A) {
  const double k = 1.0 / Determinant(A);
  Mat3 R;
  R(0, 0) = (A(1, 1) * A(2, 2) - A(1, 2) * A(2, 1)) * k;
  R(0, 1) = (A(0, 2) * A(2, 1) - A(0, 1) * A(2, 2)) * k;
  R(0, 2) = (A(0, 1) * A(1, 2) - A(0, 2) * A(1, 1)) * k;
  R(1, 0) = (A(1, 2) * A(2, 0) - A(1, 0) * A(2, 2)) * k;
  R(1, 1) = (A(0, 0) * A(2, 2) - A(0, 2) * A(2, 0)) * k;
  R(1, 2) = (A(0, 2) * A(1, 0) - A(0, 0) * A(1, 2)) * k;
  R(2, 0) = (A(1, 0) * A(2, 1) - A(1, 1) * A(2, 0)) * k;
  R(2, 1) = (A(0, 1) * A(2, 0) - A(0, 0) * A(2, 1)) * k;
  R(2, 2) = (A(0, 0) * A(1, 1) - A(0, 1) * A(1, 0)) * k;
  return R;
}

Mat3 Skew(const Vec3& a) {
  Mat3 S;
  S(0, 1) = -a[2];
  S(0, 2) = a[1];
  S(1, 0) = a[2];
  S(1, 2) = -a[0];
  S(2, 0) = -a[1];
  S(2, 1) = a[0];
  return S;
}

Mat3 Outer(const Vec3& a, const Vec3& b) {
  Mat3 R;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      R(i, j) = a[i] * b[j];
    }
  }
  return R;
}

Mat3 QuatToDcm(const Quat& q) {
  return (q.s * q.s - Dot(q.v, q.v)) * Mat3::Identity() +
         2.0 * Outer(q.v, q.v) - (2.0 * q.s) * Skew(q.v);
}

Quat DcmToQuat(const Mat3& C) {
  // Shepperd's method: divide by the largest of the four components.
  const double tr = C(0, 0) + C(1, 1) + C(2, 2);
  // Each entry equals 4 * (component)^2 for q1, q2, q3, q4 respectively.
  const double c[4] = {1 + 2 * C(0, 0) - tr, 1 + 2 * C(1, 1) - tr,
                       1 + 2 * C(2, 2) - tr, 1 + tr};
  const int i = static_cast<int>(std::max_element(c, c + 4) - c);

  Quat q;
  if (i == 3) {
    const double s = 0.5 * std::sqrt(c[3]);
    q = {{(C(1, 2) - C(2, 1)) / (4 * s), (C(2, 0) - C(0, 2)) / (4 * s),
          (C(0, 1) - C(1, 0)) / (4 * s)},
         s};
  } else if (i == 0) {
    const double q1 = 0.5 * std::sqrt(c[0]);
    q = {{q1, (C(0, 1) + C(1, 0)) / (4 * q1), (C(2, 0) + C(0, 2)) / (4 * q1)},
         (C(1, 2) - C(2, 1)) / (4 * q1)};
  } else if (i == 1) {
    const double q2 = 0.5 * std::sqrt(c[1]);
    q = {{(C(0, 1) + C(1, 0)) / (4 * q2), q2, (C(1, 2) + C(2, 1)) / (4 * q2)},
         (C(2, 0) - C(0, 2)) / (4 * q2)};
  } else {
    const double q3 = 0.5 * std::sqrt(c[2]);
    q = {{(C(2, 0) + C(0, 2)) / (4 * q3), (C(1, 2) + C(2, 1)) / (4 * q3), q3},
         (C(0, 1) - C(1, 0)) / (4 * q3)};
  }
  return Normalized(q);
}

double RotationAngle(const Quat& q) {
  return 2.0 * std::acos(std::clamp(std::fabs(q.s), 0.0, 1.0));
}

Mat3 Euler321ToDcm(double yaw, double pitch, double roll) {
  const double c1 = std::cos(roll), s1 = std::sin(roll);
  const double c2 = std::cos(pitch), s2 = std::sin(pitch);
  const double c3 = std::cos(yaw), s3 = std::sin(yaw);
  Mat3 R1, R2, R3;
  R1(0, 0) = 1;
  R1(1, 1) = c1;
  R1(1, 2) = s1;
  R1(2, 1) = -s1;
  R1(2, 2) = c1;
  R2(0, 0) = c2;
  R2(0, 2) = -s2;
  R2(1, 1) = 1;
  R2(2, 0) = s2;
  R2(2, 2) = c2;
  R3(0, 0) = c3;
  R3(0, 1) = s3;
  R3(1, 0) = -s3;
  R3(1, 1) = c3;
  R3(2, 2) = 1;
  return R1 * (R2 * R3);
}

Vec3 DcmToEuler321(const Mat3& C) {
  return {std::atan2(C(0, 1), C(0, 0)),
          -std::asin(std::clamp(C(0, 2), -1.0, 1.0)),
          std::atan2(C(1, 2), C(2, 2))};
}

namespace {

// Builds an orthonormal frame [t1 t2 t3] from a primary and secondary vector.
Mat3 TriadFrame(const Vec3& p, const Vec3& s) {
  const Vec3 t1 = Normalized(p);
  Vec3 t2 = Cross(t1, s);
  if (Norm(t2) < 1e-8) {
    // Vectors are parallel: pick any direction perpendicular to t1.
    const Vec3 helper = std::fabs(t1[0]) < 0.9 ? Vec3{1, 0, 0} : Vec3{0, 1, 0};
    t2 = Cross(t1, helper);
  }
  t2 = Normalized(t2);
  const Vec3 t3 = Cross(t1, t2);
  return Mat3::FromColumns(t1, t2, t3);
}

}  // namespace

Mat3 Triad(const Vec3& primary_body, const Vec3& secondary_body,
           const Vec3& primary_inertial, const Vec3& secondary_inertial) {
  // C = T_body * T_inertial^T
  return TriadFrame(primary_body, secondary_body) *
         Transpose(TriadFrame(primary_inertial, secondary_inertial));
}

}  // namespace satsim
