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

  Fixed quantize(const std::vector<Encoder>& encoders, const std::vector<double>& raw, int q);

  // The fixed-point network of the hardware: power-of-two weight exponents per input column, half-to-even rounding,
  // biases at the accumulator's finest step, unsigned activations after ReLU, unrounded outputs.
  class Network {
  public:
    explicit Network(const nlohmann::json& j);
    const std::vector<Encoder>& inputs() const { return inputs_; }
    int q() const { return q_; }
    int layer(const std::string& name) const;
    Fixed quantizeInputs(const std::vector<double>& raw) const { return quantize(inputs_, raw, q_); }
    std::vector<double> linear(int layer, const Fixed& x) const;
    Fixed activate(int layer, const Fixed& x) const;

  private:
    std::vector<int64_t> accumulate(const Layer& L, const Fixed& x, int& acc) const;
    int q_;
    std::vector<Encoder> inputs_;
    std::vector<std::string> layerNames_;
    std::vector<Layer> layers_;
  };

  Fixed concat(const Fixed& a, const Fixed& b);
  Fixed select(const Fixed& a, const std::vector<int>& idx);
  std::vector<Encoder> encoders(const nlohmann::json& list);

  enum Quantity {
    kQInvPt = 0,
    kQTanL,
    kQAbsEta,
    kQNStubs,
    kQNMissInterior,
    kQChi2XYRed,
    kQChi2ZRed,
    kQChi2BendRed,
    kQTrkMVA1,
    kQSigKFRInv,
    kQSigKFPhi,
    kQSigKFTanL,
    kQSigKFZ0,
    kQRInvPt,
    kQRTanL,
    kQDZ0Refit,
    kQDTanLRefit,
    kQDInvPtRefit,
    kQBgDD0,
    kQBgDZ0,
    kQBgDRInv,
    kQBgDPhi,
    kQBgDTanL,
    kQBgChi2,
    kQRefitPerformed,
    kQAnyWindowTruncated,
    kQNCrossings,
    kQNAcceptedHits,
    kQMaxWindowMult,
    kQChi2IncXTot,
    kQChi2IncYTot,
    kQChi2IncAlphaTot,
    kQChi2IncBetaTot,
    kQLnSvSigma2Sum,
    kQAbsFitD0,
    kQBgLadder,
    kQFinalVar = kQBgLadder + 4,
    kQOT = kQFinalVar + kNPar,
    kNTrackQuantities = kQOT + kNOTInputs
  };

  enum SurfaceQuantity {
    kSQCrossed = 0,
    kSQAttached,
    kSQSChi2X,
    kSQSChi2Y,
    kSQSChi2Alpha,
    kSQSChi2Beta,
    kSQUsed,
    kSQPostU,
    kSQPostV,
    kSQDPos,
    kSQS1,
    kSQS2,
    kSQDct,
    kSQDph,
    kNSurfaceQuantities
  };

  constexpr int kNQuantities = kNTrackQuantities + kNSurf * kNSurfaceQuantities;
  constexpr int quantity(int surface, SurfaceQuantity q) {
    return kNTrackQuantities + surface * kNSurfaceQuantities + q;
  }
  using Quantities = std::array<double, kNQuantities>;
  int quantityIndex(const std::string& name);

  struct TrackView {
    OTTrack ot;
    Params fit{};
    const BRGBLTrackInfo* info = nullptr;
    const BRGBLSurfaceInfo* surfaces = nullptr;
  };

  struct SixOutputs {
    std::array<double, 5> logSigma{};  // d0, z0, tanL, 1/R, phi0
    std::vector<double> knots;
    std::array<double, 3> start{};  // at 0.01 cm, 0.1 cm and the first crossing (-999 without one)
  };

  struct CorrectionOutputs {
    std::vector<double> raw;
    Vec5 correction = Vec5::Zero();
  };

  struct Outputs {
    int window = 0;
    double clean = -999;
    std::array<double, 5> logSigma{};  // d0, z0, tanL, 1/R, phi0
    std::array<double, 3> start{};
    Vec5 correction = Vec5::Zero();  // true - fit, in the chain's parameter order
    bool hasCorrections = false;
  };

  class TrackMVAs {
  public:
    TrackMVAs(const PayloadFiles& files, const Model& model, bool corrections);
    Outputs evaluate(const TrackView& t) const;

    int window(const TrackView& t) const;
    Quantities quantities(const TrackView& t) const;
    std::vector<double> sixInputs(const Quantities& q) const;
    std::vector<double> correctionInputs(const Quantities& q) const;
    SixOutputs six(const std::vector<double>& sixInputs, const Quantities& q, int window, double firstRadius) const;
    double clean(const std::vector<double>& sixInputs, int window) const;
    CorrectionOutputs corrections(const Quantities& q, int window) const;

    bool hasCorrections() const { return corr_ != nullptr; }
    const std::map<std::string, std::array<double, 2>>& outputRanges() const { return outputRanges_; }

  private:
    const Model& model_;
    std::unique_ptr<Network> six_, corr_;
    std::vector<int> sixIdx_, corrIdx_, lateIdx_;
    std::vector<Encoder> lateD0_;
    std::vector<int> skipIdx_;
    int trunk0_ = -1, trunk1_ = -1, sixLayer_ = -1, skipLayer_ = -1, start1_ = -1, start2_ = -1;
    int l0_ = -1, l1_ = -1, l2_ = -1;
    std::array<int, 5> sixIndex_{};
    std::array<std::array<double, 6>, 2> sixBase_{};
    std::vector<double> knotsLn_;
    double windowD0_ = 0.02;
    std::array<std::unique_ptr<Forest>, 2> clean_;
    std::array<int, 5> corrParam_{};
    std::array<std::array<double, 5>, 2> corrScale_{};
    std::array<double, 5> corrUnit_{};
    std::map<std::string, std::array<double, 2>> outputRanges_;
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

  int interiorMissingLayers(unsigned hitPattern);

}  // namespace smartpixels::brgbl::mva

#endif
