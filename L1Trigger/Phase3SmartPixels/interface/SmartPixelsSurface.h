#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsSurface_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsSurface_h

// Inner-tracker surface codes and the cluster-table order.
// Surface code: 1-4 = barrel layers; 10 + pxfDisk on the discs (11-18 TFPX, 19-22 TEPX).

#include "DataFormats/DetId/interface/DetId.h"
#include "DataFormats/SiPixelDetId/interface/PixelSubdetector.h"
#include "DataFormats/TrackerCommon/interface/TrackerTopology.h"
#include "FWCore/Utilities/interface/Exception.h"

#include <array>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace smartpixels {

  constexpr unsigned kDiscSurfaceOffset = 10;
  constexpr unsigned kMaxSurfaceCode = 22;

  inline bool isDiscSurface(unsigned surface) { return surface > kDiscSurfaceOffset; }

  inline unsigned discScopeMaxDisk(const std::string& scope) {
    if (scope == "none")
      return 0;
    if (scope == "sp")
      return 4;
    if (scope == "tfpx")
      return 8;
    if (scope == "all")
      return 99;
    throw cms::Exception("Configuration") << "discScope must be none|sp|tfpx|all, got '" << scope << "'";
  }

  inline unsigned surfaceCode(DetId did, const TrackerTopology& topo, unsigned maxLayer, unsigned maxDisk) {
    if (did.subdetId() == PixelSubdetector::PixelBarrel) {
      const unsigned lay = topo.pxbLayer(did);
      return (lay >= 1 && lay <= maxLayer) ? lay : 0;
    }
    if (did.subdetId() == PixelSubdetector::PixelEndcap) {
      const unsigned disk = topo.pxfDisk(did);
      return (disk >= 1 && disk <= maxDisk) ? kDiscSurfaceOffset + disk : 0;
    }
    return 0;
  }

  inline std::array<bool, kMaxSurfaceCode + 1> activeSurfaces(const std::string& mask) {
    std::array<bool, kMaxSurfaceCode + 1> active{};
    for (unsigned k = 0; k < 4 && k < mask.size(); ++k) {
      active[k + 1] = (mask[k] == '1');
      active[kDiscSurfaceOffset + k + 1] = (mask[k] == '1');
    }
    return active;
  }

  // 0-3 = barrel layers 1-4, 4-7 = discs 1-4; -1 for any other surface code
  inline int surfaceIndex(unsigned surface) {
    if (surface >= 1 && surface <= 4)
      return surface - 1;
    if (surface >= kDiscSurfaceOffset + 1 && surface <= kDiscSurfaceOffset + 4)
      return surface - kDiscSurfaceOffset + 3;
    return -1;
  }

  inline uint8_t surfaceHitBit(unsigned surface) {
    const int i = surfaceIndex(surface);
    return i < 0 ? 0 : static_cast<uint8_t>(1u << i);
  }

  // Barrel pass, then disc pass. DetSets are held by value: the DetSetVector iterator yields a proxy
  // by value, so its address would dangle.
  template <typename DSV>
  std::vector<std::pair<typename DSV::value_type, unsigned>> clusterTableOrder(
      const DSV& hits, const TrackerTopology& topo, unsigned maxLayer, unsigned maxDisk) {
    std::vector<std::pair<typename DSV::value_type, unsigned>> out;
    for (const bool discPass : {false, true})
      for (const auto& ds : hits) {
        const unsigned s = surfaceCode(DetId(ds.detId()), topo, maxLayer, maxDisk);
        if (s != 0 && isDiscSurface(s) == discPass)
          out.emplace_back(ds, s);
      }
    return out;
  }

  template <typename DSV>
  std::unordered_map<uint32_t, unsigned> clusterRowBase(const DSV& hits,
                                                        const TrackerTopology& topo,
                                                        unsigned maxLayer,
                                                        unsigned maxDisk) {
    std::unordered_map<uint32_t, unsigned> base;
    unsigned running = 0;
    for (const auto& [ds, s] : clusterTableOrder(hits, topo, maxLayer, maxDisk)) {
      base[ds.detId()] = running;
      running += ds.size();
    }
    return base;
  }

}  // namespace smartpixels

#endif
