#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsBRGBLHelix_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsBRGBLHelix_h

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace smartpixels::brgbl {

  // Parameter order of the coefficient sets and of every correction.
  enum Par { kD0 = 0, kZ0, kRInv, kPhi0, kTanL, kNPar };

  using Params = std::array<double, kNPar>;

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

  // Transverse arc length to radius r; d0 is neglected in the arc.
  inline double sAtR(double r, double rInv) {
    if (std::abs(rInv) < 1e-9)
      return r;
    return 2 * std::asin(std::clamp(rInv * r / 2, -1.0, 1.0)) / rInv;
  }

  inline double zAtR(double r, const Params& p) { return p[kZ0] + p[kTanL] * sAtR(r, p[kRInv]); }

  // Radius where the helix reaches global z; NaN when it moves away from z or curls up before.
  inline double rAtZ(double z, const Params& p) {
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    if (std::abs(p[kTanL]) < 1e-6)
      return nan;
    const double s = (z - p[kZ0]) / p[kTanL];
    if (!(s > 0))
      return nan;
    const double rho = p[kRInv];
    if (std::abs(rho * s) >= M_PI)
      return nan;
    if (std::abs(rho) < 1e-9)
      return s;
    return std::abs(2 * std::sin(std::clamp(rho * s / 2, -M_PI / 2, M_PI / 2)) / rho);
  }

  inline double dirPhiAtR(double r, const Params& p) { return p[kPhi0] - p[kRInv] * sAtR(r, p[kRInv]); }

}  // namespace smartpixels::brgbl

#endif
