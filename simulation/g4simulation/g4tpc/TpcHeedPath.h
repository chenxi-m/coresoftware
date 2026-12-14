#ifndef G4TPC_TPCHEEDPATH_H
#define G4TPC_TPCHEEDPATH_H

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <system_error>

namespace TpcHeed
{
  // Resolve once at hybrid initialization. A broken override must not silently
  // select a different calibration. Table validates the contents on loading.
  inline std::string tablePath(const std::string& overridePath)
  {
    std::string path = overridePath;
    if (path.empty())
    {
      const char* file = std::getenv("SPHENIX_TPC_HEED_TABLE");
      const char* root = std::getenv("CALIBRATIONROOT");
      if (file && *file)
      {
        path = file;
      }
      else if (root && *root)
      {
        path = (std::filesystem::path(root) / "TPC/HEED/v1/tpc_heed_v1.bin").string();
      }
    }
    std::error_code error;
    if (path.empty() || !std::filesystem::is_regular_file(path, error) || !std::ifstream(path, std::ios::binary))
    {
      throw std::runtime_error("No readable TPC HEED table" +
                               (path.empty() ? std::string() : " at " + path) +
                               ". Check the explicit file, SPHENIX_TPC_HEED_TABLE or "
                               "$CALIBRATIONROOT/TPC/HEED/v1/tpc_heed_v1.bin.");
    }
    return path;
  }
}  // namespace TpcHeed

#endif
