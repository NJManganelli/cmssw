#ifndef DataFormats_Phase3SmartPixels_SmartPixelsNanoPrecision_h
#define DataFormats_Phase3SmartPixels_SmartPixelsNanoPrecision_h

// Mantissa bits of the SmartPixels cluster table columns, shared with the output emulator.

#include "DataFormats/Math/interface/libminifloat.h"

namespace smartpixels::nanoprecision {

  constexpr int kLocalPosition = 16;  // localX, localY
  constexpr int kGlobalZ = 16;        // globalZ
  constexpr int kAngle = 12;          // localCotAlpha, localCotBeta, tpLocalCotAlpha, tpLocalCotBeta

  inline float stored(float v, int bits) { return MiniFloatConverter::reduceMantissaToNbitsRounding(v, bits); }

}  // namespace smartpixels::nanoprecision

#endif
