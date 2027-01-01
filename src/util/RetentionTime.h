#ifndef RETENTION_TIME_H
#define RETENTION_TIME_H

#include <cmath>
#include <limits>
#include <string>

#include "StringUtils.h"

/**
 * Retention times that may be unknown. Inside Crux they are in minutes: readers
 * convert to minutes, and writers of formats that define another unit convert
 * back (#753). Spectra hold an unknown retention time as NaN. This class is the one place that makes, tests, reads and writes it,
 * so that it never reaches an output as 0 or as whatever text the platform
 * uses for NaN.
 */
class RetentionTime {
 public:
  static double Unknown() {
    return std::numeric_limits<double>::quiet_NaN();
  }

  // Both keep an unknown retention time unknown.
  static double FromSeconds(double seconds) { return seconds / 60; }
  static double ToSeconds(double rt) { return rt * 60; }

  static bool IsKnown(double rt) { return !std::isnan(rt); }

  /**
   * Read a retention time. An empty field, "nan" and "null" mean unknown.
   * \returns false if the text is none of these and not a number.
   */
  static bool TryParse(const std::string& text, double* rt) {
    const std::string value = StringUtils::ToLower(StringUtils::Trim(text));
    if (value.empty() || value == "nan" || value == "-nan" || value == "null") {
      *rt = Unknown();
      return true;
    }
    return StringUtils::TryFromString(value, rt);
  }

  /**
   * Write a retention time, or the given text if it is unknown.
   */
  static std::string ToString(double rt, int decimals,
                              const std::string& unknown = "") {
    return IsKnown(rt) ? StringUtils::ToString(rt, decimals) : unknown;
  }
};

#endif // RETENTION_TIME_H
