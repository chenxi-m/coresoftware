#include "TpcHeedPath.h"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

namespace
{
  void check(bool ok)
  {
    if (!ok)
    {
      throw std::runtime_error("Unexpected HEED path resolution");
    }
  }

  void mustFail(const std::string& path)
  {
    try
    {
      TpcHeed::tablePath(path);
    }
    catch (const std::runtime_error& e)
    {
      check(std::string(e.what()).find("SPHENIX_TPC_HEED_TABLE") != std::string::npos);
      return;
    }
    throw std::runtime_error("Expected HEED path error");
  }
}  // namespace

int main()
{
  using TpcHeed::tablePath;
  namespace fs = std::filesystem;
  check(unsetenv("CALIBRATIONROOT") == 0);
  check(unsetenv("SPHENIX_TPC_HEED_TABLE") == 0);
  mustFail("");

  std::string root = (fs::temp_directory_path() / "test-heed-path-XXXXXX").string();
  check(mkdtemp(root.data()) != nullptr);
  const std::string file = root + "/TPC/HEED/v1/tpc_heed_v1.bin";
  const std::string other = root + "/other.bin";
  check(setenv("CALIBRATIONROOT", root.c_str(), 1) == 0);
  mustFail("");
  fs::create_directories(fs::path(file).parent_path());
  std::ofstream(file).put('a');
  std::ofstream(other).put('b');
  check(tablePath("") == file);
  check(setenv("SPHENIX_TPC_HEED_TABLE", other.c_str(), 1) == 0);
  check(tablePath("") == other);
  check(tablePath(file) == file);
  mustFail(root);
  mustFail(root + "/missing");
  fs::remove(other);
  mustFail("");
  check(tablePath(file) == file);
  check(setenv("SPHENIX_TPC_HEED_TABLE", "", 1) == 0);
  check(tablePath("") == file);
  fs::remove_all(root);
}
