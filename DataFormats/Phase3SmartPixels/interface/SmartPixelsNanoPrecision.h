#ifndef DataFormats_Phase3SmartPixels_SmartPixelsNanoPrecision_h
#define DataFormats_Phase3SmartPixels_SmartPixelsNanoPrecision_h

// Mantissa bits of the SmartPixels cluster table columns, shared with the output emulator.

#include "DataFormats/Math/interface/libminifloat.h"

namespace smartpixels::nanoprecision {

  constexpr int kLocalPosition = 16;
  constexpr int kGlobalZ = 16;
  constexpr int kAngle = 12;

  inline float stored(float v, int bits) { return MiniFloatConverter::reduceMantissaToNbitsRounding(v, bits); }

}  // namespace smartpixels::nanoprecision

#endif
