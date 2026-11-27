#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLPayloadFiles.h"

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
        throw cms::Exception("SmartPixelsBRGBL") << "cannot read " << path;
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

  PayloadFiles::PayloadFiles(const std::string& manifest) : manifestPath_(resolve(manifest)) {
    const std::string text = readFile(manifestPath_);
    manifestMd5_ = cms::Digest(text).digest().toString();
    manifest_ = std::make_shared<const nlohmann::json>(nlohmann::json::parse(text));
    if (manifest_->at("schema").get<std::string>() != "brgbl-payload-1")
      throw cms::Exception("SmartPixelsBRGBL") << manifestPath_ << ": unknown payload schema";
    dir_ = std::filesystem::path(manifestPath_).parent_path().string();
    prefix_ = manifest_->at("file_prefix").get<std::string>();
  }

  std::string PayloadFiles::path(const std::string& name) const {
    const auto& files = manifest_->at("files");
    if (!files.contains(name) || files.at(name).at("role").get<std::string>() != "payload")
      throw cms::Exception("SmartPixelsBRGBL") << manifestPath_ << " lists no payload file " << name;
    return (std::filesystem::path(dir_) / name).string();
  }

  std::string PayloadFiles::text(const std::string& name) const {
    const std::string p = path(name);
    std::string t = readFile(p);
    if (cms::Digest(t).digest().toString() != manifest_->at("files").at(name).at("md5").get<std::string>())
      throw cms::Exception("SmartPixelsBRGBL") << p << ": md5 differs from the manifest's";
    return t;
  }

  nlohmann::json PayloadFiles::json(const std::string& name) const { return nlohmann::json::parse(text(name)); }

}  // namespace smartpixels::brgbl
