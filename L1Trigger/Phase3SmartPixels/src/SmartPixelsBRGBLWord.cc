#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLWord.h"

#include "FWCore/Utilities/interface/Exception.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>

namespace smartpixels::brgbl::mva {

  int inFitMask(int entryPattern, int fitPattern) {
    int mask = 0, j = 0;
    for (int s = 0; s < 8; ++s)
      if (entryPattern >> s & 1)
        mask |= ((fitPattern >> s) & 1) << j++;
    return mask;
  }

  Word::Word(const nlohmann::json& layout, int setNumberBits, int totalBits) {
    build(layout, nullptr, setNumberBits, totalBits);
  }

  Word::Word(const nlohmann::json& layout,
             const std::map<std::string, std::array<double, 2>>& mvaRanges,
             int setNumberBits,
             int totalBits) {
    build(layout, &mvaRanges, setNumberBits, totalBits);
  }

  void Word::build(const nlohmann::json& layout,
                   const std::map<std::string, std::array<double, 2>>* mvaRanges,
                   int setNumberBits,
                   int totalBits) {
    static const std::map<std::string, Field::Kind> kinds{{"flag", Field::kFlag},
                                                          {"signed", Field::kSigned},
                                                          {"range", Field::kRange},
                                                          {"raw", Field::kRaw},
                                                          {"bins", Field::kBins},
                                                          {"set", Field::kSetNumber},
                                                          {"zero", Field::kZero}};
    if (layout.value("rounding", "") != "half_up")
      throw cms::Exception("Configuration") << "the word layout's rounding is not half_up";
    if (setNumberBits < 1 || setNumberBits > 62)
      throw cms::Exception("Configuration")
          << "setNumberBits " << setNumberBits << " cannot hold the set number's two reserved codes";
    hasRanges_ = mvaRanges != nullptr;
    int used = 0, reserved = -1, setFields = 0;
    for (const auto& f : layout.at("fields")) {
      Field x;
      x.name = f.at("name").get<std::string>();
      x.bits = f.at("bits").get<int>();
      x.kind = kinds.at(f.at("kind").get<std::string>());
      if (x.kind == Field::kSetNumber) {
        if (setNumberBits < x.bits)
          throw cms::Exception("Configuration")
              << "setNumberBits " << setNumberBits << " is below the layout's " << x.bits << "-bit set number";
        x.bits = setNumberBits;
        noSet_ = (int64_t(1) << setNumberBits) - 1;
        ++setFields;
      }
      if (x.kind == Field::kSigned)
        x.signedRange = f.at("range").get<double>();
      if (x.kind == Field::kRange && mvaRanges) {
        if (f.contains("range_from")) {
          const auto it = mvaRanges->find(f.at("range_from").get<std::string>());
          if (it == mvaRanges->end())
            throw cms::Exception("Configuration") << "no output range for the word's field " << x.name;
          x.lo = it->second[0];
          x.hi = it->second[1];
        } else {
          x.lo = f.at("range").at(0).get<double>();
          x.hi = f.at("range").at(1).get<double>();
        }
      }
      if (x.kind == Field::kBins)
        x.edges = f.at("edges").get<std::vector<double>>();
      if (x.kind == Field::kZero)
        reserved = fields_.size();
      else
        used += x.bits;
      fields_.push_back(x);
    }
    if (setFields != 1)
      throw cms::Exception("Configuration") << "the word layout has " << setFields << " set-number fields, not one";
    if (reserved < 0 || used > totalBits)
      throw cms::Exception("Configuration") << "the word's fields take " << used << " of " << totalBits << " bits";
    fields_[reserved].bits = totalBits - used;
  }

  int Word::field(const std::string& name) const {
    for (size_t i = 0; i < fields_.size(); ++i)
      if (fields_[i].name == name)
        return i;
    throw cms::Exception("Configuration") << "the word has no field " << name;
  }

  int64_t Word::encode(int field, double v) const {
    const Field& f = fields_.at(field);
    const int64_t top = (int64_t(1) << f.bits) - 1;
    switch (f.kind) {
      case Field::kFlag:
        return v != 0;
      case Field::kSigned: {
        const double lsb = 2 * f.signedRange / std::ldexp(1., f.bits);
        const int64_t half = int64_t(1) << (f.bits - 1);
        return std::clamp(roundHalfUp(v / lsb), -half, half - 1) & top;
      }
      case Field::kRange: {
        if (!hasRanges_)
          throw cms::Exception("LogicError") << "the word's field " << f.name << " has no range";
        const double step = (f.hi - f.lo) / std::ldexp(1., f.bits);
        return std::clamp(static_cast<int64_t>(std::floor((v - f.lo) / step)), int64_t(0), top);
      }
      case Field::kRaw:
        return std::clamp(static_cast<int64_t>(v), int64_t(0), top);
      case Field::kBins:
        return std::clamp<int64_t>(std::upper_bound(f.edges.begin(), f.edges.end(), v) - f.edges.begin() - 1, 0, top);
      case Field::kSetNumber:
        throw cms::Exception("LogicError") << "the set number is encoded by setNumberCode";
      default:
        return 0;
    }
  }

  std::array<uint64_t, 3> Word::pack(const std::vector<int64_t>& codes) const {
    if (codes.size() != fields_.size())
      throw cms::Exception("LogicError") << codes.size() << " codes for a word of " << fields_.size() << " fields";
    std::array<uint64_t, 3> w{};
    int pos = 0;
    for (size_t i = 0; i < fields_.size(); ++i) {
      const int64_t code = fields_[i].kind == Field::kZero ? 0 : codes[i];
      for (int b = 0; b < fields_[i].bits; ++b, ++pos)
        if (code >> b & 1)
          w[pos / 64] |= uint64_t(1) << (pos % 64);
    }
    return w;
  }

  std::vector<int64_t> Word::unpack(const std::array<uint64_t, 3>& w) const {
    std::vector<int64_t> out;
    int pos = 0;
    for (const auto& f : fields_) {
      int64_t code = 0;
      for (int b = 0; b < f.bits; ++b, ++pos)
        code |= int64_t(w[pos / 64] >> (pos % 64) & 1) << b;
      out.push_back(code);
    }
    return out;
  }

  double Word::decode(int field, int64_t code) const {
    const Field& f = fields_.at(field);
    switch (f.kind) {
      case Field::kSigned: {
        const int64_t half = int64_t(1) << (f.bits - 1);
        const int64_t s = code >= half ? code - 2 * half : code;
        return s * 2 * f.signedRange / std::ldexp(1., f.bits);
      }
      case Field::kRange:
        if (!hasRanges_)
          throw cms::Exception("LogicError") << "the word's field " << f.name << " has no range";
        return f.lo + (code + 0.5) * (f.hi - f.lo) / std::ldexp(1., f.bits);
      default:
        return code;
    }
  }

}  // namespace smartpixels::brgbl::mva
