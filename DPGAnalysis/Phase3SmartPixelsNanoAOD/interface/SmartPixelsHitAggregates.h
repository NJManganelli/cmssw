#ifndef DPGAnalysis_Phase3SmartPixelsNanoAOD_SmartPixelsHitAggregates_h
#define DPGAnalysis_Phase3SmartPixelsNanoAOD_SmartPixelsHitAggregates_h

// Per-track aggregates of the accepted refit hits, from chi2 increments rounded as the refit-hit table stores them.

#include "DataFormats/Math/interface/libminifloat.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsRefitSidecar.h"

#include <algorithm>
#include <cmath>
#include <vector>

namespace smartpixels::heads {

  constexpr int kStoredChi2Bits = 12;  // mantissa bits of the chi2Inc columns of L1SmartPixelsRefitTableProducer

  struct HitAggregates {
    double nangle = 0., chi2AnglePerCl = 0., chi2PosPerHit = 0., meanWindowMult = 0., maxAnglePull = 0.,
           secondAnglePull = 0., maxPosPull = 0.;
    float chi2TotX = 0.f, chi2TotY = 0.f, chi2TotAlpha = 0.f;
  };

  // accepted hits of one track, in visit order
  class HitAggregator {
  public:
    void add(bool hasAlpha,
             float chi2IncX,
             float chi2IncY,
             float chi2IncAlpha,
             double windowMult,
             double pullAlpha,
             double pullX,
             double pullY) {
      a_.chi2TotX += chi2IncX;
      a_.chi2TotY += chi2IncY;
      a_.chi2TotAlpha += chi2IncAlpha;
      nacc_ += 1.;
      a_.nangle += hasAlpha;
      sumAngle_ += hasAlpha ? static_cast<double>(chi2IncAlpha) : 0.;
      sumPos_ += static_cast<double>(chi2IncX) + static_cast<double>(chi2IncY);
      sumWm_ += windowMult;
      const double p = hasAlpha ? std::abs(pullAlpha) : 0.;
      if (nPull_ == 0 || p > a_.maxAnglePull) {
        a_.secondAnglePull = nPull_ == 0 ? 0. : a_.maxAnglePull;
        a_.maxAnglePull = p;
      } else if (nPull_ == 1 || p > a_.secondAnglePull)
        a_.secondAnglePull = p;
      ++nPull_;
      a_.maxPosPull = std::max(a_.maxPosPull, std::max(std::abs(pullX), std::abs(pullY)));
    }
    HitAggregates result() const {
      HitAggregates r = a_;
      r.chi2AnglePerCl = sumAngle_ / std::max(r.nangle, 1.);
      r.chi2PosPerHit = sumPos_ / std::max(nacc_, 1.);
      r.meanWindowMult = sumWm_ / std::max(nacc_, 1.);
      if (nPull_ < 2)
        r.secondAnglePull = 0.;
      return r;
    }

  private:
    HitAggregates a_;
    double nacc_ = 0., sumAngle_ = 0., sumPos_ = 0., sumWm_ = 0.;
    int nPull_ = 0;
  };

  inline HitAggregates hitAggregates(const std::vector<SmartPixelsRefitHitInfo>& hits) {
    HitAggregator agg;
    for (const auto& h : hits) {
      if (!(h.flags & hitflag::kHitAccepted))
        continue;
      agg.add(h.flags & hitflag::kHasAlpha,
              MiniFloatConverter::reduceMantissaToNbitsRounding(h.chi2IncX, kStoredChi2Bits),
              MiniFloatConverter::reduceMantissaToNbitsRounding(h.chi2IncY, kStoredChi2Bits),
              MiniFloatConverter::reduceMantissaToNbitsRounding(h.chi2IncAlpha, kStoredChi2Bits),
              h.windowMult,
              h.pullAlpha,
              h.pullX,
              h.pullY);
    }
    return agg.result();
  }

}  // namespace smartpixels::heads

#endif
