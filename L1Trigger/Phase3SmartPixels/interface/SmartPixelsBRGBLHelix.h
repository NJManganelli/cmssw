#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsBRGBLHelix_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsBRGBLHelix_h

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace smartpixels::brgbl {

  enum Par { kD0 = 0, kZ0, kRInv, kPhi0, kTanL, kNPar };

  using Params = std::array<double, kNPar>;

  // The transverse arc length of a payload's chain: d0 neglected (payloads without chain_version, or "d0_free"), or
  // exact from the point of closest approach.
  enum class ArcLength { kD0Free, kExact };

  inline double wrapPhi(double x) {
    double m = std::fmod(x + M_PI, 2 * M_PI);
    if (m < 0)
      m += 2 * M_PI;
    return m - M_PI;
  }

  inline double phiAtR(double r, const Params& p) {
    const double arg = (p[kD0] + p[kRInv] * (r * r + p[kD0] * p[kD0]) / 2) / (r * (1 + p[kRInv] * p[kD0]));
    return p[kPhi0] - std::asin(std::clamp(arg, -1.0, 1.0));
  }

  // Transverse arc length to radius r. d0-free: clamped, never NaN; exact: through the chord c from the point of closest
  // approach, NaN where the helix does not reach r.
  inline double sAtR(double r, const Params& p, ArcLength arc) {
    const double rho = p[kRInv];
    if (arc == ArcLength::kD0Free) {
      if (std::abs(rho) < 1e-9)
        return r;
      return 2 * std::asin(std::clamp(rho * r / 2, -1.0, 1.0)) / rho;
    }
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    const double d0 = p[kD0], den = 1 + rho * d0;
    if (!(den > 0))
      return nan;
    const double c = std::sqrt((r * r - d0 * d0) / den);
    if (std::abs(rho) < 1e-9)
      return c;
    const double x = rho * c / 2;
    if (std::abs(x) > 1)
      return nan;
    return 2 * std::asin(x) / rho;
  }

  inline double zAtR(double r, const Params& p, ArcLength arc) { return p[kZ0] + p[kTanL] * sAtR(r, p, arc); }

  // Radius where the helix reaches global z; NaN when it moves away from z or curls up before.
  inline double rAtZ(double z, const Params& p, ArcLength arc) {
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    if (std::abs(p[kTanL]) < 1e-6)
      return nan;
    const double s = (z - p[kZ0]) / p[kTanL];
    if (!(s > 0))
      return nan;
    const double rho = p[kRInv];
    if (std::abs(rho * s) >= M_PI)
      return nan;
    if (arc == ArcLength::kD0Free) {
      if (std::abs(rho) < 1e-9)
        return s;
      return std::abs(2 * std::sin(std::clamp(rho * s / 2, -M_PI / 2, M_PI / 2)) / rho);
    }
    const double d0 = p[kD0], den = 1 + rho * d0;
    if (!(den > 0))
      return nan;
    const double c = std::abs(rho) < 1e-9 ? s : 2 * std::sin(rho * s / 2) / rho;
    return std::sqrt(d0 * d0 + den * c * c);
  }

  inline double dirPhiAtR(double r, const Params& p, ArcLength arc) { return p[kPhi0] - p[kRInv] * sAtR(r, p, arc); }

}  // namespace smartpixels::brgbl

#endif
