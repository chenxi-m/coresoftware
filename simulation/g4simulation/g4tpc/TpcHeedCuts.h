#ifndef G4TPC_TPCHEEDCUTS_H
#define G4TPC_TPCHEEDCUTS_H

#include <memory>

class G4LogicalVolume;
class G4ProductionCuts;
class G4Step;
class G4UserLimits;

namespace TpcHeed
{
  // The detector owns the returned limits and optional private cuts.
  G4UserLimits* makeHybridLimits(double configuredStep);
  std::unique_ptr<G4ProductionCuts> configureGas(G4LogicalVolume& gas, int mode);

  // Check the final, material-specific threshold after physics initialization.
  void verifyCut(const G4Step& step);
}  // namespace TpcHeed

#endif
