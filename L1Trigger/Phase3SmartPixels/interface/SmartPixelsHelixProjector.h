#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsHelixProjector_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsHelixProjector_h

// -*- C++ -*-
// Analytic helix propagation to inner-tracker barrel layers and discs with module lookup; no material effects.

#include <array>
#include <utility>
#include <vector>

#include "DataFormats/GeometryVector/interface/GlobalPoint.h"
#include "DataFormats/GeometryVector/interface/GlobalVector.h"
#include "DataFormats/GeometryVector/interface/LocalPoint.h"
#include "DataFormats/GeometryVector/interface/LocalVector.h"

class TrackerGeometry;
class TrackerTopology;
class MagneticField;
class GeomDet;
class PixelGeomDetUnit;

namespace smartpixels {

  // rInv signed 1/R [cm^-1]; phi0 momentum phi at the point of closest approach (x0, y0, z0) [cm];
  // tanL = pz/pt; pt [GeV].
  struct HelixParams {
    double rInv = 0.;
    double phi0 = 0.;
    double x0 = 0.;
    double y0 = 0.;
    double z0 = 0.;
    double tanL = 0.;
    double pt = 1.;
  };

  struct Crossing {
    bool valid = false;
    int layer = 0;                       // surface code (SmartPixelsSurface.h)
    const PixelGeomDetUnit* det = nullptr;
    unsigned int detId = 0;
    GlobalPoint global;
    LocalPoint local;
    GlobalVector globalMom;
    LocalVector localMom;
    double cotAlpha = 0.;                // p_x / p_z in the module frame
    double cotBeta = 0.;                 // p_y / p_z in the module frame
    double bLocalX = 0., bLocalY = 0., bLocalZ = 0.;  // [T]
  };

  class HelixProjector {
  public:
    HelixProjector() = default;

    // Rebuilds only when the geometry, nLayers or nDiscs change.
    void build(const TrackerGeometry& geom, const TrackerTopology& topo, int nLayers, int nDiscs = 0);

    bool ready() const { return built_ && geomTag_ != nullptr; }
    int nLayers() const { return static_cast<int>(layerModules_.size()); }
    int nDiscs() const { return static_cast<int>(discZ_.size()); }
    double layerRadius(int layer1based) const { return layerRadius_.at(layer1based - 1); }

    // Transverse arc length from the point of closest approach to the nominal surface,
    // or -1 if not reached within half a turn.
    // crossed: that point lies within the surface's module extent widened by margin [cm].
    double pathToSurface(const HelixParams& helix, unsigned surface, double margin, bool& crossed) const;

    Crossing crossSurface(const HelixParams& helix, unsigned surface, const MagneticField& field,
                          double predAngleMaxAbs = 0.) const;

    // Invalid if the helix misses the layer or every module,
    // or if |cotAlpha| or |cotBeta| exceeds predAngleMaxAbs (> 0).
    Crossing crossLayer(const HelixParams& helix, int layer1based, const MagneticField& field,
                        double predAngleMaxAbs = 0.) const;

    Crossing crossDisc(const HelixParams& helix, int disk, const MagneticField& field,
                       double predAngleMaxAbs = 0.) const;

  private:
    // Newton re-propagation onto each candidate module plane, then the nearest module containing the crossing.
    Crossing land(const HelixParams& helix,
                  double sTransverse,
                  const std::vector<std::pair<double, const GeomDet*>>& candidates,
                  int surface,
                  const MagneticField& field,
                  double predAngleMaxAbs) const;

    bool built_ = false;
    const TrackerGeometry* geomTag_ = nullptr;  // identity of the cached geometry
    int nLayersReq_ = 0;
    int nDiscsReq_ = 0;
    std::vector<std::vector<const GeomDet*>> layerModules_;
    std::vector<double> layerRadius_;                            // [layer-1] mean r [cm]
    std::vector<double> layerHalfZ_;                             // [layer-1] max |z| of the modules [cm]
    std::vector<std::array<std::vector<const GeomDet*>, 2>> discModules_;  // [disk-1][z < 0, z > 0]
    std::vector<double> discZ_;                                  // [disk-1] mean |z| [cm]
    std::vector<std::pair<double, double>> discR_;               // [disk-1] module radial extent [cm]
    std::vector<double> discMaxHalfDiag_;                        // [disk-1] largest module half-diagonal [cm]
  };

}  // namespace smartpixels

#endif
