#ifndef DataFormats_Phase3SmartPixels_SmartPixelsFrames_h
#define DataFormats_Phase3SmartPixels_SmartPixelsFrames_h

// Conversion of SmartPixels module-frame angles (cotAlpha, cotBeta) to a global direction (dirPhi, dirCotTheta),
// using each module's own rotation.

#include "DataFormats/GeometryVector/interface/GlobalPoint.h"
#include "DataFormats/GeometryVector/interface/GlobalVector.h"
#include "DataFormats/GeometryVector/interface/LocalVector.h"
#include "DataFormats/SiPixelDetId/interface/PixelSubdetector.h"

#include <cmath>
#include <utility>

namespace smartpixels {

  struct GlobalDirection {
    float dirPhi = -999.f;
    float dirCotTheta = -999.f;
    float sigDirPhi = -999.f;
    float sigDirCotTheta = -999.f;
    bool valid = false;
  };

  inline double dPhiWrap(double a, double b) {
    double d = a - b;
    while (d > M_PI)
      d -= 2 * M_PI;
    while (d <= -M_PI)
      d += 2 * M_PI;
    return d;
  }

  // A track from the interaction point crosses a barrel module away from the beam axis and a disc module away
  // from z = 0. Returns {projection of g on that outward axis times a positive scale, the scale}.
  template <typename Det>
  inline std::pair<double, double> outwardProjection(const Det& det, const GlobalVector& g) {
    const auto pos = det.position();
    if (det.geographicalId().subdetId() == PixelSubdetector::PixelEndcap)
      return {g.z() * pos.z(), std::abs(pos.z())};
    return {g.x() * pos.x() + g.y() * pos.y(), std::hypot(pos.x(), pos.y())};
  }

  template <typename Det>
  inline GlobalDirection toGlobalDirection(const Det& det, double cotAlpha, double cotBeta,
                                           double sigAlpha = -1., double sigBeta = -1.) {
    GlobalDirection out;
    if (!(std::isfinite(cotAlpha) && std::isfinite(cotBeta)))
      return out;
    // (cotAlpha, cotBeta, 1) fixes a line, not a direction: both ratios are invariant under v -> -v and the sign
    // of the module normal varies from module to module, so the sense is taken from outwardProjection.
    const auto oriented = [&](double ca, double cb) {
      GlobalVector g = det.toGlobal(LocalVector(ca, cb, 1.0));
      if (outwardProjection(det, g).first < 0.)
        g = GlobalVector(-g.x(), -g.y(), -g.z());
      return g;
    };
    const GlobalVector gv = oriented(cotAlpha, cotBeta);
    const double pt = std::hypot(gv.x(), gv.y());
    if (!(pt > 1e-12))
      return out;
    out.dirPhi = static_cast<float>(std::atan2(gv.y(), gv.x()));
    out.dirCotTheta = static_cast<float>(gv.z() / pt);
    out.valid = true;

    if (sigAlpha > 0. || sigBeta > 0.) {
      double vPhi = 0., vCot = 0.;
      const double base_phi = out.dirPhi, base_cot = out.dirCotTheta;
      for (int k = 0; k < 2; ++k) {
        const double sg = (k == 0) ? sigAlpha : sigBeta;
        if (!(sg > 0.))
          continue;
        // The perturbed vector takes the same orientation rule, or an inward-normal module would give a
        // spurious pi difference.
        const GlobalVector gp = oriented(cotAlpha + (k == 0 ? sg : 0.), cotBeta + (k == 1 ? sg : 0.));
        const double ptp = std::hypot(gp.x(), gp.y());
        if (!(ptp > 1e-12))
          continue;
        const double dphi = dPhiWrap(std::atan2(gp.y(), gp.x()), base_phi);
        const double dcot = gp.z() / ptp - base_cot;
        vPhi += dphi * dphi;
        vCot += dcot * dcot;
      }
      out.sigDirPhi = static_cast<float>(std::sqrt(vPhi));
      out.sigDirCotTheta = static_cast<float>(std::sqrt(vCot));
    }
    return out;
  }

  // Closure check of toGlobalDirection. The ratio test cannot see a reversed direction, so the sense is checked
  // first; a direction within senseTol of perpendicular to the outward axis has no preferred sense and passes.
  template <typename Det>
  inline bool closesBackToModule(const Det& det, const GlobalDirection& g,
                                 double cotAlpha, double cotBeta, double tol = 1e-3, double senseTol = 1e-5) {
    if (!g.valid)
      return true;
    const double st = 1.0 / std::hypot(1.0, static_cast<double>(g.dirCotTheta));
    const GlobalVector gv(std::cos(g.dirPhi) * st,
                          std::sin(g.dirPhi) * st,
                          g.dirCotTheta * st);
    const auto [outward, scale] = outwardProjection(det, gv);
    if (outward < -senseTol * scale)
      return false;
    const LocalVector lv = det.toLocal(gv);
    if (!(std::abs(lv.z()) > 1e-12))
      return true;  // grazing in the module frame: the ratio is ill-conditioned
    return std::abs(lv.x() / lv.z() - cotAlpha) < tol && std::abs(lv.y() / lv.z() - cotBeta) < tol;
  }

  struct GlobalCylindrical {
    float r, phi, z;
  };

  inline GlobalCylindrical toGlobalCylindrical(const GlobalPoint& gp) {
    return {std::hypot(gp.x(), gp.y()), std::atan2(gp.y(), gp.x()), gp.z()};
  }

}  // namespace smartpixels

#endif
