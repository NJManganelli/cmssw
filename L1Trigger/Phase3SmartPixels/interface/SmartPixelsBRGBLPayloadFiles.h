#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsBRGBLPayloadFiles_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsBRGBLPayloadFiles_h

#include <nlohmann/json_fwd.hpp>

#include <memory>
#include <string>

namespace smartpixels::brgbl {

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

  private:
    std::string manifestPath_, manifestMd5_, prefix_, dir_;
    std::shared_ptr<const nlohmann::json> manifest_;
  };

}  // namespace smartpixels::brgbl

#endif
