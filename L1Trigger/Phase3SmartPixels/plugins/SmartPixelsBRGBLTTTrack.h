#ifndef L1Trigger_Phase3SmartPixels_plugins_SmartPixelsBRGBLTTTrack_h
#define L1Trigger_Phase3SmartPixels_plugins_SmartPixelsBRGBLTTTrack_h

#include "DataFormats/L1TrackTrigger/interface/TTTrack.h"
#include "DataFormats/L1TrackTrigger/interface/TTTypes.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBL.h"

#include <array>
#include <vector>

namespace smartpixels::brgbl {

  using L1Track = TTTrack<Ref_Phase2TrackerDigi_>;
  using L1TrackCollection = std::vector<L1Track>;

  constexpr std::array<int, kNPar> kTTTrackOrder{{kRInv, kPhi0, kTanL, kZ0, kD0}};

  inline Params parameters(const L1Track& t) { return {t.d0(), t.z0(), t.rInv(), t.phi(), t.tanL()}; }

  inline OTTrack otTrack(const L1Track& t) {
    const auto& cov = t.helixCovMat();
    Params variance{};
    for (int a = 0; a < kNPar; ++a)
      variance[kTTTrackOrder[a]] = cov(a, a);
    return makeOTTrack(parameters(t),
                       t.momentum().perp(),
                       variance,
                       t.chi2XYRed(),
                       t.chi2ZRed(),
                       t.chi2BendRed(),
                       t.getStubRefs().size(),
                       t.trkMVA1(),
                       t.hitPattern());
  }

  inline L1Track withParameters(const L1Track& base, const Params& p, double bField, const L1Track::CovMat& cov) {
    L1Track t(p[kRInv],
              p[kPhi0],
              p[kTanL],
              p[kZ0],
              p[kD0],
              base.chi2XY(),
              base.chi2Z(),
              base.trkMVA1(),
              base.trkMVA2(),
              base.trkMVA3(),
              base.hitPattern(),
              base.nFitPars(),
              bField,
              base.phiSector(),
              base.etaSector(),
              base.chi2BendRed(),
              base.trackSeedType(),
              cov);
    t.setStubRefs(base.getStubRefs());
    t.setTrackWordBits();
    return t;
  }

}  // namespace smartpixels::brgbl

#endif
