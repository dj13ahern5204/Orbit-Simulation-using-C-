#include "satsim/tle.h"

#include <cmath>
#include <cstddef>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "satsim/astro_time.h"

namespace satsim {
namespace {

// Removes trailing whitespace and Windows '\r' line endings.
std::string TrimRight(std::string s) {
  while (!s.empty() && (s.back() == '\r' || s.back() == '\n' ||
                        s.back() == ' ' || s.back() == '\t')) {
    s.pop_back();
  }
  return s;
}

// TLE checksum: sum of all digits in columns 1-68, with each '-' counting as
// 1, modulo 10. It must equal the digit in column 69.
bool TleChecksumOk(const std::string& line) {
  if (line.size() < 69) return false;
  int sum = 0;
  for (int i = 0; i < 68; ++i) {
    const char c = line[i];
    if (c >= '0' && c <= '9') {
      sum += c - '0';
    } else if (c == '-') {
      sum += 1;
    }
  }
  return line[68] - '0' == sum % 10;
}

// Parses a number from the fixed column range [start, start + length)
// (0-based start).
double TleField(const std::string& line, int start, int length) {
  return std::stod(line.substr(start, length));
}

// Parses the B* field, written in "assumed decimal" form:
// " 12345-3" means 0.12345e-3.
double ParseBstar(const std::string& field) {
  const double sign = field[0] == '-' ? -1.0 : 1.0;
  const double mantissa = std::stod("0." + field.substr(1, 5));
  const int exponent = std::stoi(field.substr(6, 2));
  return sign * mantissa * std::pow(10.0, exponent);
}

}  // namespace

Tle ParseTle(const std::string& name, const std::string& line1,
             const std::string& line2) {
  if (line1.size() < 69 || line2.size() < 69 || line1[0] != '1' ||
      line2[0] != '2') {
    throw std::runtime_error("Malformed TLE lines for '" + name + "'");
  }
  if (!TleChecksumOk(line1) || !TleChecksumOk(line2)) {
    throw std::runtime_error("TLE checksum failed for '" + name +
                             "' (a line was probably mistyped)");
  }

  Tle t;
  t.line1 = line1;
  t.line2 = line2;
  t.catalog_number = std::stoi(line1.substr(2, 5));
  t.name = name.empty() ? "SAT " + std::to_string(t.catalog_number) : name;

  const int epoch_year = std::stoi(line1.substr(18, 2));
  const double epoch_day = TleField(line1, 20, 12);
  t.epoch_jd = JulianDateFromTleEpoch(epoch_year, epoch_day);
  t.bstar = ParseBstar(line1.substr(53, 8));

  t.inclination_deg = TleField(line2, 8, 8);
  t.raan_deg = TleField(line2, 17, 8);
  t.eccentricity = std::stod("0." + line2.substr(26, 7));
  t.arg_perigee_deg = TleField(line2, 34, 8);
  t.mean_anomaly_deg = TleField(line2, 43, 8);
  t.mean_motion_rev_per_day = TleField(line2, 52, 11);
  return t;
}

std::vector<Tle> ReadTleFile(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("Could not open TLE file: " + path);

  // Keep only non-empty lines.
  std::vector<std::string> lines;
  for (std::string line; std::getline(in, line);) {
    line = TrimRight(line);
    if (!line.empty()) lines.push_back(line);
  }

  std::vector<Tle> result;
  std::size_t i = 0;
  while (i < lines.size()) {
    std::string name;
    // A line that is not "1 ..." is a name line (3-line format).
    if (lines[i].rfind("1 ", 0) != 0) {
      name = lines[i];
      // Space-Track puts "0 " before names.
      if (name.rfind("0 ", 0) == 0) name = name.substr(2);
      ++i;
    }
    if (i + 1 >= lines.size()) {
      throw std::runtime_error("Incomplete TLE at end of file: " + path);
    }
    result.push_back(ParseTle(name, lines[i], lines[i + 1]));
    i += 2;
  }
  if (result.empty()) throw std::runtime_error("No TLEs found in " + path);
  return result;
}

}  // namespace satsim
