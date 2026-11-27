#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsOTClusterTruth_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsOTClusterTruth_h

#include <map>

#include "DataFormats/L1TrackTrigger/interface/TTTypes.h"
#include "SimDataFormats/Associations/interface/TTClusterAssociationMap.h"
#include "SimDataFormats/TrackingAnalysis/interface/TrackingParticle.h"

namespace smartpixels {

  // Dominant TrackingParticle of an OT cluster: the one with the largest summed pT among its associated TPs.
  // Unlike findTrackingParticlePtr(), it is non-null for combinatoric clusters; ties go to the lowest TP key.
  template <typename T>
  TrackingParticlePtr dominantTrackingParticle(const TTClusterAssociationMap<T>& assoc,
                                               const TTClusterRefT<T>& cluster) {
    std::map<TrackingParticlePtr, double> weight;
    for (const auto& tp : assoc.findTrackingParticlePtrs(cluster))
      if (tp.isNonnull())
        weight[tp] += tp->pt();
    TrackingParticlePtr best;
    double bestWeight = 0.;
    for (const auto& [tp, w] : weight)
      if (w > bestWeight) {
        best = tp;
        bestWeight = w;
      }
    return best;
  }

}  // namespace smartpixels

#endif
