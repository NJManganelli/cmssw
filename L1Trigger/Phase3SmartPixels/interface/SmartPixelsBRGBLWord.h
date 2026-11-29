#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsBRGBLWord_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsBRGBLWord_h

#include <nlohmann/json_fwd.hpp>

#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <string>
#include <vector>

namespace smartpixels::brgbl::mva {

  inline int64_t roundHalfUp(double v) { return static_cast<int64_t>(std::floor(v + 0.5)); }

  // The word's in-fit mask: bit j set when the j-th surface of the entry read (surface order IL1 ... ID4) is fitted.
  int inFitMask(int entryPattern, int fitPattern);

  class Word {
  public:
    struct Field {
      std::string name;
      int bits = 0;
      enum Kind { kFlag, kSigned, kRange, kRaw, kBins, kSetNumber, kZero } kind = kRaw;
      double signedRange = 0;
      double lo = 0, hi = 0;
      std::vector<double> edges;
    };
    Word(const nlohmann::json& layout, int setNumberBits, int totalBits = 192);
    Word(const nlohmann::json& layout,
         const std::map<std::string, std::array<double, 2>>& mvaRanges,
         int setNumberBits,
         int totalBits = 192);

    const std::vector<Field>& fields() const { return fields_; }
    int field(const std::string& name) const;
    int64_t encode(int field, double v) const;
    std::array<uint64_t, 3> pack(const std::vector<int64_t>& codes) const;
    std::vector<int64_t> unpack(const std::array<uint64_t, 3>& w) const;
    double decode(int field, int64_t code) const;

    int64_t noSetCode() const { return noSet_; }
    int64_t outOfRangeCode() const { return noSet_ - 1; }
    int64_t setNumberCode(int number) const {
      return number >= 0 && number < outOfRangeCode() ? number : outOfRangeCode();
    }

  private:
    void build(const nlohmann::json& layout,
               const std::map<std::string, std::array<double, 2>>* mvaRanges,
               int setNumberBits,
               int totalBits);
    std::vector<Field> fields_;
    int64_t noSet_ = 0;
    bool hasRanges_ = false;
  };

}  // namespace smartpixels::brgbl::mva

#endif
