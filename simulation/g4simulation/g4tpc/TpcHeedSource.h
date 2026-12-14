#ifndef G4TPC_TPCHEEDSOURCE_H
#define G4TPC_TPCHEEDSOURCE_H

#include "TpcHeedTypes.h"

#include <memory>
#include <random>
#include <string>
#include <vector>

class PHField;
class PHG4Hit;
class PHParameters;

namespace TpcHeed
{
  class Direct;
  class Table;

  // Stored in G4GEOPARAM_TPC. Each G4HIT_TPC also carries a versioned
  // hit_type and signed projectile PDG in index_i, independent of truth IDs.
  enum Mode : int { Off = 0, Hybrid = 1, Microscopic = 2 };
  enum class Role : int { Deposit, Projectile, ReplacedDelta };
  constexpr int tag(int mode, Role role)
  {
    return 0x48450100 + 16 * mode + static_cast<int>(role);
  }
  Role roleOf(int mode, const PHG4Hit& hit);
  bool eligible(const PHG4Hit& hit);
  void checkParams(const PHParameters& params);
  // Evaluate in envelope coordinates, before evaluating the diffusion width.
  bool inGas(double radius, double z, double stepStartZ,
             double minR, double maxR, double minAbsZ, double maxAbsZ);

  class Source
  {
   public:
    Source(int mode, const PHField& field, const std::string& path, unsigned int seed);
    ~Source();
    void reseed(unsigned int seed) { m_rng.seed(seed); }
    // The returned collisions remain valid until the next call.
    const std::vector<Collision>& generate(const PHG4Hit& hit);

   private:
    const PHField& m_field;
    std::mt19937_64 m_rng;
    std::unique_ptr<Table> m_table;
#ifdef G4TPC_DIRECT_HEED
    std::unique_ptr<Direct> m_direct;
#endif
    std::vector<Collision> m_collisions;
    bool m_warnedAngle{false};
  };
}  // namespace TpcHeed

#endif
