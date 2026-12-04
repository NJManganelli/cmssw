#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLPayloadFiles.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLSidecar.h"

#include "FWCore/ParameterSet/interface/FileInPath.h"
#include "FWCore/Utilities/interface/Digest.h"
#include "FWCore/Utilities/interface/Exception.h"

#include <nlohmann/json.hpp>

#include <filesystem>
#include <fstream>
#include <sstream>

namespace smartpixels::brgbl {

  namespace {
    std::string readFile(const std::string& path) {
      std::ifstream in(path, std::ios::binary);
      if (!in)
        throw cms::Exception("Configuration") << "cannot read " << path;
      std::ostringstream ss;
      ss << in.rdbuf();
      return ss.str();
    }

    std::string resolve(const std::string& path) {
      if (std::filesystem::exists(path))
        return path;
      return edm::FileInPath(path).fullPath();
    }
  }  // namespace

  std::optional<int> switchedOffSurfaces(const std::string& scenario) {
    if (scenario.size() != 4)
      return std::nullopt;
    int off = 0;
    for (int k = 0; k < 4; ++k) {
      if (scenario[k] == 'I')
        off |= 1 << (kIL1 + k) | 1 << (kID1 + k);
      else if (scenario[k] != 'A')
        return std::nullopt;
    }
    if (off == (1 << kNSurf) - 1)
      return std::nullopt;
    return off;
  }

  PayloadFiles::PayloadFiles(const std::string& manifest) : manifestPath_(resolve(manifest)) {
    const std::string text = readFile(manifestPath_);
    manifestMd5_ = cms::Digest(text).digest().toString();
    manifest_ = std::make_shared<const nlohmann::json>(nlohmann::json::parse(text));
    if (manifest_->at("schema").get<std::string>() != "brgbl-payload-1")
      throw cms::Exception("Configuration") << manifestPath_ << ": unknown payload schema";
    dir_ = std::filesystem::path(manifestPath_).parent_path().string();
    prefix_ = manifest_->at("file_prefix").get<std::string>();
    const auto& m = *manifest_;
    if (m.contains("detector_scenario")) {
      const auto& d = m.at("detector_scenario");
      const auto off = d.is_string() ? switchedOffSurfaces(d.get<std::string>()) : std::nullopt;
      if (!off)
        throw cms::Exception("Configuration")
            << manifestPath_ << ": detector_scenario is " << d.dump() << ", expected four letters A or I, not all I";
      detector_ = d.get<std::string>();
      offSurfaces_ = *off;
    }
    if (!m.contains("quantization_scenario") || !m.at("quantization_scenario").is_string())
      throw cms::Exception("Configuration") << manifestPath_ << ": no quantization_scenario";
    quantization_ = m.at("quantization_scenario").get<std::string>();
    if (prefix_.rfind(detector_ + "_" + quantization_ + "_", 0) != 0)
      throw cms::Exception("Configuration") << manifestPath_ << ": file_prefix '" << prefix_ << "' is not that of "
                                            << detector_ << " " << quantization_;
  }

  void PayloadFiles::requireScenarios(const std::string& detector, const std::string& quantization) const {
    if (detector_ != detector || quantization_ != quantization)
      throw cms::Exception("Configuration") << manifestPath_ << " is the payload of " << detector_ << " "
                                            << quantization_ << ", the set is " << detector << " " << quantization;
  }

  std::string PayloadFiles::path(const std::string& name) const {
    const auto& files = manifest_->at("files");
    if (!files.contains(name) || files.at(name).at("role").get<std::string>() != "payload")
      throw cms::Exception("Configuration") << manifestPath_ << " lists no payload file " << name;
    return (std::filesystem::path(dir_) / name).string();
  }

  std::string PayloadFiles::text(const std::string& name) const {
    const std::string p = path(name);
    std::string t = readFile(p);
    if (cms::Digest(t).digest().toString() != manifest_->at("files").at(name).at("md5").get<std::string>())
      throw cms::Exception("Configuration") << p << ": md5 differs from the manifest's";
    return t;
  }

  nlohmann::json PayloadFiles::json(const std::string& name) const { return nlohmann::json::parse(text(name)); }

}  // namespace smartpixels::brgbl
