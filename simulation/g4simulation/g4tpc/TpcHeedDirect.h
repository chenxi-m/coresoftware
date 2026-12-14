#ifndef G4TPC_TPCHEEDDIRECT_H
#define G4TPC_TPCHEEDDIRECT_H

#include "TpcHeedTypes.h"

#include <memory>
#include <random>
#include <vector>

namespace TpcHeed
{
  /// Microscopic reference for a single gas step. Available with --enable-direct-heed.
  class Direct
  {
   public:
    Direct();
    ~Direct();
    Direct(const Direct&) = delete;
    Direct& operator=(const Direct&) = delete;

    /// Replace out with the full HEED cascades. The caller applies TPC acceptance.
    void generate(const Step& step, std::mt19937_64& rng, std::vector<Collision>& out);

   private:
    struct Impl;
    std::unique_ptr<Impl> m_impl;
  };
}  // namespace TpcHeed

#endif
