#ifndef G4TPC_TPCHEEDTABLE_H
#define G4TPC_TPCHEEDTABLE_H

#include "TpcHeedTypes.h"

#include <memory>
#include <random>
#include <string>
#include <vector>

namespace TpcHeed
{
  // Whole HEED cascades, below a 50 keV transfer, in a 1.4 T training field.
  // The payload is immutable. Each sampler call uses only the caller's RNG.
  class Table
  {
   public:
    static constexpr double minBetaGamma = 0.2;
    static constexpr double maxBetaGamma = 80.;
    static constexpr double maxEta = 1.2;

    explicit Table(const std::string& path);
    ~Table();

    // Positions in cm, times in ns, transfer in eV. Coordinates outside the
    // beta*gamma and absolute eta_B grids use the nearest boundary.
    void generate(const Step& step, std::mt19937_64& rng, std::vector<Collision>& out) const;

   private:
    struct Data;
    std::unique_ptr<const Data> m_data;
  };
}  // namespace TpcHeed

#endif
