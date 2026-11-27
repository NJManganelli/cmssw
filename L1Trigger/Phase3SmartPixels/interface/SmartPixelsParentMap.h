#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsParentMap_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsParentMap_h

// Parent momentum and TrackingParticle index of a PixelDigiSimLink, keyed by (EncodedEventId rawId,
// SimTrack trackId). Built from the TrackingParticles' g4Tracks because the persisted SimTrack container
// holds the signal event only.

#include <map>
#include <utility>

#include "DataFormats/Math/interface/LorentzVector.h"
#include "SimDataFormats/EncodedEventId/interface/EncodedEventId.h"
#include "SimDataFormats/Track/interface/SimTrackContainer.h"
#include "SimDataFormats/TrackingAnalysis/interface/TrackingParticle.h"

namespace smartpixels {

  using ParentMomentumMap = std::map<std::pair<unsigned int, unsigned int>, math::XYZTLorentzVectorD>;
  using ParentTpIndexMap = std::map<std::pair<unsigned int, unsigned int>, int>;

  inline ParentMomentumMap buildParentMomentumMap(const std::vector<TrackingParticle>& tps,
                                                  const edm::SimTrackContainer* signalSimTracks) {
    ParentMomentumMap m;
    for (const auto& tp : tps) {
      const unsigned int evt = tp.eventId().rawId();
      for (const auto& g4 : tp.g4Tracks())
        m.emplace(std::make_pair(evt, g4.trackId()), g4.momentum());
    }
    if (signalSimTracks) {
      const unsigned int sig = EncodedEventId(0, 0).rawId();
      for (const auto& st : *signalSimTracks)
        m.emplace(std::make_pair(sig, st.trackId()), st.momentum());  // no overwrite: TPs win
    }
    return m;
  }

  inline ParentTpIndexMap buildParentTpIndexMap(const std::vector<TrackingParticle>& tps) {
    ParentTpIndexMap m;
    for (size_t i = 0; i < tps.size(); ++i) {
      const unsigned int evt = tps[i].eventId().rawId();
      for (const auto& g4 : tps[i].g4Tracks())
        m.emplace(std::make_pair(evt, g4.trackId()), static_cast<int>(i));
    }
    return m;
  }

}  // namespace smartpixels

#endif
