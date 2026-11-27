#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsBRGBLTrackMVA_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsBRGBLTrackMVA_h

#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBL.h"

#include <array>
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace smartpixels::brgbl::mva {

  double log2Mitchell(double v);

  // One input of a network: its encoder and its fixed-point fraction.
  struct Encoder {
    std::string name;
    enum Kind { kLin, kLog, kLog1p, kSlog1p, kLog1m } kind = kLin;
    double eps = 1, c = 0;
    int k = 0, I = 2, valid = -1, frac = 0;
    double encode(double x) const;
  };

  struct Layer {
    std::vector<std::vector<int>> W;  // [output][input]
    std::vector<int> wFrac;
    std::vector<double> b;
    std::optional<int> actFrac;
  };

  // A quantized value: integer code at a binary fraction.
  struct Fixed {
    std::vector<int64_t> code;
    std::vector<int> frac;
  };

  // The fixed-point network of the hardware: power-of-two weight exponents per input column, half-to-even rounding,
  // biases at the accumulator's finest step, unsigned activations after ReLU, unrounded outputs.
  class Network {
  public:
    Network(const nlohmann::json& j);
    const std::vector<Encoder>& inputs() const { return inputs_; }
    Fixed quantizeInputs(const std::vector<double>& raw) const;
    std::vector<double> linear(const std::string& layer, const Fixed& x) const;
    Fixed activate(const std::string& layer, const Fixed& x) const;
    int q() const { return q_; }
    const nlohmann::json& json() const { return j_; }

  private:
    std::vector<int64_t> accumulate(const Layer& L, const Fixed& x, int& acc) const;
    const Layer& layer(const std::string& name) const;
    nlohmann::json j_;
    int q_;
    std::vector<Encoder> inputs_;
    std::map<std::string, Layer> layers_;
  };

  Fixed concat(const Fixed& a, const Fixed& b);
  Fixed select(const Fixed& a, const std::vector<int>& idx);
  std::vector<Encoder> encoders(const nlohmann::json& list);

  // What the MVAs read of one BR-GBL track.
  struct TrackView {
    Params ot{}, fit{};
    double otPt = 0, otEta = 0;
    std::array<float, kNOTInputs> otInputs{};  // as OTTrack::inputs
    unsigned otHitPattern = 0;
    const BRGBLTrackInfo* info = nullptr;
    const BRGBLSurfaceInfo* surfaces = nullptr;  // 8 entries
  };

  struct Outputs {
    int window = 0;
    float clean = -999.f;
    std::array<float, 5> logSigma{};  // d0, z0, tanL, 1/R, phi0
    std::array<float, 13> knots{};
    std::array<float, 3> start{};  // at 0.01 cm, 0.1 cm and the first crossing (-999 without one)
    std::array<float, 10> rawCorrections{};
    Vec5 correction = Vec5::Zero();  // true - fit, in the chain's parameter order
    bool hasCorrections = false;
  };

  class TrackMVAs {
  public:
    TrackMVAs(const PayloadFiles& files, bool corrections);
    Outputs evaluate(const TrackView& t) const;

    std::vector<double> sixInputs(const TrackView& t) const;
    std::vector<double> correctionInputs(const TrackView& t) const;
    const nlohmann::json& sixJson() const { return six_->json(); }

  private:
    std::array<double, 2> d0Inputs(const TrackView& t) const;
    double sigmaNoise(int surface, double absEta, int coordinate) const;

    std::unique_ptr<Network> six_, corr_;
    std::vector<Encoder> lateD0_;
    std::vector<int> skipIdx_;
    std::array<int, 5> sixIndex_{};
    std::array<std::array<double, 6>, 2> sixBase_{};
    std::vector<double> knotsLn_;
    double windowD0_ = 0.02;
    std::array<std::unique_ptr<Forest>, 2> clean_;
    std::array<std::array<std::array<double, 4>, 7>, kNSurf> sigma_{};
    std::array<std::array<double, 2>, 4> ladderR_{};
    std::array<int, 5> corrParam_{};
    std::array<std::array<double, 5>, 2> corrScale_{};
    std::array<double, 5> corrUnit_{};
  };

  // The 192-bit output word: fields packed from bit 0 upward in the payload's order.
  class Word {
  public:
    struct Field {
      std::string name;
      int bits = 0;
      enum Kind { kFlag, kSigned, kRange, kRaw, kBins, kSetNumber, kZero } kind = kRaw;
      double lo = 0, hi = 0;  // kSigned: +-hi; kRange: [lo, hi]
      std::vector<double> edges;
    };
    Word(const nlohmann::json& layout, const nlohmann::json& mvaRanges, int setNumberBits, int totalBits = 192);
    std::array<uint64_t, 3> pack(const std::map<std::string, double>& values, int64_t setNumberCode) const;
    std::map<std::string, int64_t> unpackCodes(const std::array<uint64_t, 3>& w) const;
    double decode(const std::string& field, int64_t code) const;
    int64_t encode(const Field& f, double v) const;
    const std::vector<Field>& fields() const { return fields_; }

    int64_t noSetCode() const { return noSet_; }
    int64_t outOfRangeCode() const { return noSet_ - 1; }
    int64_t setNumberCode(int number) const { return number >= 0 && number < outOfRangeCode() ? number : outOfRangeCode(); }

  private:
    std::vector<Field> fields_;
    int64_t noSet_ = 0;
  };

  int interiorMissingLayers(unsigned hitPattern);

}  // namespace smartpixels::brgbl::mva

#endif
