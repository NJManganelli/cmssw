#ifndef DataFormats_Phase3SmartPixels_SmartPixelsRecHitTruth_h
#define DataFormats_Phase3SmartPixels_SmartPixelsRecHitTruth_h

// Truth for SmartPixelsRecHit as a separate product, aligned entry by entry (same DetSet order) with the
// rechit collection of the same producer.

#include "DataFormats/Common/interface/DetSetVectorNew.h"
#include "SimDataFormats/TrackingAnalysis/interface/TrackingParticle.h"
#include "SimDataFormats/TrackingAnalysis/interface/TrackingParticleFwd.h"

#include <cstdint>

class SmartPixelsRecHitTruth {
public:
  SmartPixelsRecHitTruth() = default;

  // TrackingParticle with the largest summed pixel charge in the cluster; null when no pixel has a sim link.
  const TrackingParticleRef& dominantTp() const { return tp_; }
  bool hasTp() const { return tp_.isNonnull(); }

  float chargeFrac() const { return chargeFrac_; }
  bool merged() const { return merged_; }

  // True incidence angles at the module from the dominant TrackingParticle's helix; -999 if unavailable.
  float trueCotAlpha() const { return trueCotAlpha_; }
  float trueCotBeta() const { return trueCotBeta_; }

  uint16_t idxInDet() const { return idxInDet_; }

  // Emulator class, for validation only: T = angle emulated from truth, C = from the CNN plus a drawn residual.
  static constexpr int8_t kEmuClassNone = -1, kEmuClassC = 0, kEmuClassT = 1;
  int8_t emuClass() const { return emuClass_; }
  void setEmuClass(int8_t c) { emuClass_ = c; }

  void set(const TrackingParticleRef& tp, float frac, bool merged,
           float trueCotAlpha, float trueCotBeta, uint16_t idxInDet) {
    tp_ = tp;
    chargeFrac_ = frac;
    merged_ = merged;
    trueCotAlpha_ = trueCotAlpha;
    trueCotBeta_ = trueCotBeta;
    idxInDet_ = idxInDet;
  }

private:
  TrackingParticleRef tp_;
  float chargeFrac_ = -999.f;
  bool merged_ = false;
  float trueCotAlpha_ = -999.f, trueCotBeta_ = -999.f;
  uint16_t idxInDet_ = 0;
  int8_t emuClass_ = kEmuClassNone;
};

using SmartPixelsRecHitTruthCollection = edmNew::DetSetVector<SmartPixelsRecHitTruth>;

#endif
