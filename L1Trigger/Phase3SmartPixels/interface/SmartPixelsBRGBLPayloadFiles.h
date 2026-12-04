#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsBRGBLPayloadFiles_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsBRGBLPayloadFiles_h

#include <nlohmann/json_fwd.hpp>

#include <memory>
#include <optional>
#include <string>

namespace smartpixels::brgbl {

  // The surfaces a detector scenario switches off (bit s: surface s); its letter k, A active or I switched off, stands
  // for layer ILk and disc IDk. Empty for a malformed scenario and for IIII, which leaves no surface.
  std::optional<int> switchedOffSurfaces(const std::string& scenario);

  class PayloadFiles {
  public:
    explicit PayloadFiles(const std::string& manifest);
    std::string text(const std::string& name) const;
    nlohmann::json json(const std::string& name) const;
    std::string path(const std::string& name) const;
    const std::string& prefix() const { return prefix_; }
    const std::string& manifestPath() const { return manifestPath_; }
    const std::string& manifestMd5() const { return manifestMd5_; }
    const nlohmann::json& manifest() const { return *manifest_; }
    // AAAA for a manifest that names no detector scenario
    const std::string& detectorScenario() const { return detector_; }
    const std::string& quantizationScenario() const { return quantization_; }
    int offSurfaces() const { return offSurfaces_; }
    // Refuses the payload of another detector or quantization scenario than the set's.
    void requireScenarios(const std::string& detector, const std::string& quantization) const;

  private:
    std::string manifestPath_, manifestMd5_, prefix_, dir_, detector_ = "AAAA", quantization_;
    int offSurfaces_ = 0;
    std::shared_ptr<const nlohmann::json> manifest_;
  };

}  // namespace smartpixels::brgbl

#endif
