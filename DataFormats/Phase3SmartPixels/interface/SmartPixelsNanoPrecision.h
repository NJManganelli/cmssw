#ifndef DataFormats_Phase3SmartPixels_SmartPixelsNanoPrecision_h
#define DataFormats_Phase3SmartPixels_SmartPixelsNanoPrecision_h

// The mantissa bits the SmartPixels cluster table (L1SmartPixelsClusterTableProducer) stores these columns with, in
// one place: the output emulator reads every input at these widths, so that the Python, reading the nano,
// reproduces every output exactly.

#include "DataFormats/Math/interface/libminifloat.h"

namespace smartpixels::nanoprecision {

  constexpr int kLocalPosition = 16;  // localX, localY
  constexpr int kGlobalZ = 16;        // globalZ (globalR and globalPhi are stored at full float)
  constexpr int kAngle = 12;          // localCotAlpha, localCotBeta, tpLocalCotAlpha, tpLocalCotBeta

  // the value the nano stores (NanoAOD's FlatTable rounding)
  inline float stored(float v, int bits) { return MiniFloatConverter::reduceMantissaToNbitsRounding(v, bits); }

}  // namespace smartpixels::nanoprecision

#endif
