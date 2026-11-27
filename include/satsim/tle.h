// Reads Two-Line Element sets (TLEs) from a text file.
//
// Accepts the usual formats found on CelesTrak / Space-Track:
//   * 3-line: a name line, then line 1 and line 2
//   * 2-line: just line 1 and line 2 (the name becomes "SAT <catalog number>")
// A file may contain many satellites. Blank lines are ignored.
//
// Field positions (columns are 1-based, as in the official format):
//   Line 1: 3-7 catalog no., 19-20 epoch year, 21-32 epoch day,
//           54-61 B* drag term
//   Line 2: 9-16 inclination, 18-25 RAAN, 27-33 eccentricity (implied "0."),
//           35-42 arg. of perigee, 44-51 mean anomaly,
//           53-63 mean motion [rev/day]
//
// Errors are reported with std::runtime_error (see STYLE.md for why this
// project keeps exceptions at its I/O boundary).

#ifndef SATSIM_TLE_H_
#define SATSIM_TLE_H_

#include <string>
#include <vector>

namespace satsim {

struct Tle {
  std::string name;
  int catalog_number = 0;
  double epoch_jd = 0.0;  // Epoch as a Julian date (UTC).
  double inclination_deg = 0.0;
  double raan_deg = 0.0;  // Right ascension of the ascending node.
  double eccentricity = 0.0;
  double arg_perigee_deg = 0.0;
  double mean_anomaly_deg = 0.0;
  double mean_motion_rev_per_day = 0.0;
  double bstar = 0.0;  // Drag term [1/Earth radii]; read but not used yet.
  std::string line1;   // Original text, kept for reference.
  std::string line2;
};

// Parses one satellite from its two element lines. Throws std::runtime_error
// on malformed input or a failed checksum.
Tle ParseTle(const std::string& name, const std::string& line1,
             const std::string& line2);

// Reads every satellite in a TLE text file. Throws std::runtime_error on
// problems.
std::vector<Tle> ReadTleFile(const std::string& path);

}  // namespace satsim

#endif  // SATSIM_TLE_H_
