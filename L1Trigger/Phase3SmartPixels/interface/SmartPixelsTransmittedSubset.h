#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsTransmittedSubset_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsTransmittedSubset_h

// -*- C++ -*-
// Quantizers and the 16-bit summary word of the SmartPixels refit output.
// bits 0-3 accepted-hit mask (IL1-IL4), 4-7 q(r-phi chi2), 8-11 q(r-z chi2), 12-14 window occupancy;
// q(c) = clamp(round(2 log2(1 + c)), 0, 15), occupancy = clamp(floor(log2(1 + m)), 0, 7).

#include <cmath>
#include <cstdint>

#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsRefitSidecar.h"

namespace smartpixels {

  inline uint8_t quantizeChi2(double c) {
    if (!(c > 0.))
      return 0;
    double v = std::round(2.0 * std::log2(1.0 + c));
    if (v < 0.)
      v = 0.;
    if (v > 15.)
      v = 15.;
    return static_cast<uint8_t>(v);
  }

  inline uint8_t quantizeOccupancy(unsigned m) {
    double v = std::floor(std::log2(1.0 + static_cast<double>(m)));
    if (v < 0.)
      v = 0.;
    if (v > 7.)
      v = 7.;
    return static_cast<uint8_t>(v);
  }

  inline uint16_t packCompactWord(uint8_t layerHitMask,
                                  double chi2RPhi,
                                  double chi2RZ,
                                  unsigned maxWindowMult) {
    uint16_t w = 0;
    w |= static_cast<uint16_t>(layerHitMask & 0xF);
    w |= static_cast<uint16_t>(quantizeChi2(chi2RPhi)) << 4;
    w |= static_cast<uint16_t>(quantizeChi2(chi2RZ)) << 8;
    w |= static_cast<uint16_t>(quantizeOccupancy(maxWindowMult) & 0x7) << 12;
    return w;
  }

  // Sentinel components (-999) are left out of the sums.
  inline uint16_t packCompactWord(const SmartPixelsRefitTrackInfo& t) {
    const double rphi = (t.chi2IncXTot > -900.f ? t.chi2IncXTot : 0.f) +
                        (t.chi2IncAlphaTot > -900.f ? t.chi2IncAlphaTot : 0.f);
    const double rz = (t.chi2IncYTot > -900.f ? t.chi2IncYTot : 0.f) +
                      (t.chi2IncBetaTot > -900.f ? t.chi2IncBetaTot : 0.f);
    return packCompactWord(t.layerHitMask, rphi, rz, t.maxWindowMult);
  }

}  // namespace smartpixels

#endif
