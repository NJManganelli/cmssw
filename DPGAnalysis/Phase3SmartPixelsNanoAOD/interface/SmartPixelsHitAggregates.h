#ifndef DPGAnalysis_Phase3SmartPixelsNanoAOD_SmartPixelsHitAggregates_h
#define DPGAnalysis_Phase3SmartPixelsNanoAOD_SmartPixelsHitAggregates_h

// The track-quality heads' per-track aggregates of the accepted refit hits (head inputs 32-38, ngtagger
// trackmva.hit_aggregates) and the chi2-increment totals of the "hitsum" definition (inputs 25-27 of the
// per-quantization-scenario models): computed from the refit's records exactly as from the stored refit-hit table,
// i.e. with every per-hit increment rounded as the nano stores it (12 mantissa bits), the totals their float sum left
// to right in visit order. Used by the slim refit tables, which store them as track columns.

#include "DataFormats/Math/interface/libminifloat.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsRefitSidecar.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <vector>

namespace smartpixels::heads {

  constexpr int kStoredChi2Bits = 12;  // L1SmartPixelsRefitTableProducer's chi2Inc* columns

  struct HitAggregates {
    double nangle = 0., chi2AnglePerCl = 0., chi2PosPerHit = 0., meanWindowMult = 0., maxAnglePull = 0.,
           secondAnglePull = 0., maxPosPull = 0.;
    float chi2TotX = 0.f, chi2TotY = 0.f, chi2TotAlpha = 0.f;
  };

  inline HitAggregates hitAggregates(const std::vector<SmartPixelsRefitHitInfo>& hits) {
    HitAggregates a;
    double nacc = 0., sumAngle = 0., sumPos = 0., sumWm = 0.;
    std::vector<double> pa;
    for (const auto& h : hits) {
      if (!(h.flags & hitflag::kHitAccepted))
        continue;
      const bool hasA = h.flags & hitflag::kHasAlpha;
      const float cx = MiniFloatConverter::reduceMantissaToNbitsRounding(h.chi2IncX, kStoredChi2Bits);
      const float cy = MiniFloatConverter::reduceMantissaToNbitsRounding(h.chi2IncY, kStoredChi2Bits);
      const float ca = MiniFloatConverter::reduceMantissaToNbitsRounding(h.chi2IncAlpha, kStoredChi2Bits);
      a.chi2TotX += cx;
      a.chi2TotY += cy;
      a.chi2TotAlpha += ca;
      nacc += 1.;
      a.nangle += hasA;
      sumAngle += hasA ? static_cast<double>(ca) : 0.;
      sumPos += static_cast<double>(cx) + static_cast<double>(cy);
      sumWm += h.windowMult;
      const double p = hasA ? std::abs(static_cast<double>(h.pullAlpha)) : 0.;
      pa.push_back(p);
      a.maxAnglePull = std::max(a.maxAnglePull, p);
      a.maxPosPull =
          std::max({a.maxPosPull, std::abs(static_cast<double>(h.pullX)), std::abs(static_cast<double>(h.pullY))});
    }
    a.chi2AnglePerCl = sumAngle / std::max(a.nangle, 1.);
    a.chi2PosPerHit = sumPos / std::max(nacc, 1.);
    a.meanWindowMult = sumWm / std::max(nacc, 1.);
    if (pa.size() >= 2) {
      std::nth_element(pa.begin(), pa.begin() + 1, pa.end(), std::greater<double>());
      a.secondAnglePull = pa[1];
    }
    return a;
  }

}  // namespace smartpixels::heads

#endif
