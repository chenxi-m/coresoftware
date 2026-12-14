#include "TpcHeedCuts.h"

#include <Geant4/G4Electron.hh>
#include <Geant4/G4LogicalVolume.hh>
#include <Geant4/G4MaterialCutsCouple.hh>
#include <Geant4/G4ProductionCuts.hh>
#include <Geant4/G4ProductionCutsTable.hh>
#include <Geant4/G4RToEConvForElectron.hh>
#include <Geant4/G4Region.hh>
#include <Geant4/G4RegionStore.hh>
#include <Geant4/G4Step.hh>
#include <Geant4/G4StepPoint.hh>
#include <Geant4/G4SystemOfUnits.hh>
#include <Geant4/G4Track.hh>
#include <Geant4/G4UserLimits.hh>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace
{
  constexpr double target = 50 * keV;

  class HybridLimits final : public G4UserLimits
  {
   public:
    explicit HybridLimits(double step)
      : G4UserLimits(step)
    {
    }

    double GetMaxAllowedStep(const G4Track& track) override
    {
      return track.GetDefinition() == G4Electron::Definition() ? std::min(fMaxStep, 0.05 * mm) : fMaxStep;
    }
  };

  double electronRange(const G4Material& material)
  {
    // Before initialization the global cuts table has no converter yet.
    // Solve in this gas without setting a global cut or energy range.
    G4RToEConvForElectron converter;
    double low = 0;
    double high = 1 * m;
    for (int i = 0; i < 40; ++i)
    {
      const double mid = (low + high) / 2;
      if (converter.Convert(mid, &material) < target)
      {
        low = mid;
      }
      else
      {
        high = mid;
      }
    }
    // Geant4 10.7's inverse range conversion is quantized. Use the
    // upper bracket, as in the standalone 50 keV validation.
    return high;
  }
}  // namespace

G4UserLimits* TpcHeed::makeHybridLimits(double configuredStep)
{
  const bool valid = std::isfinite(configuredStep) && configuredStep > 0;
  return new HybridLimits(valid ? configuredStep : std::numeric_limits<double>::max());
}

std::unique_ptr<G4ProductionCuts> TpcHeed::configureGas(G4LogicalVolume& gas, int mode)
{
  auto* region = G4RegionStore::GetInstance()->GetRegion("REGION_TPCGAS", false);
  if (!region)
  {
    if (mode == 0)
    {
      return nullptr;
    }
    region = new G4Region("REGION_TPCGAS");
  }
  std::unique_ptr<G4ProductionCuts> cuts;
  if (mode == 1)
  {
    auto* inherited = region->GetProductionCuts();
    if (!inherited)
    {
      inherited = G4ProductionCutsTable::GetProductionCutsTable()->GetDefaultProductionCuts();
    }
    cuts = std::make_unique<G4ProductionCuts>(*inherited);
    cuts->SetProductionCut(electronRange(*gas.GetMaterial()), idxG4ElectronCut);
    region->SetProductionCuts(cuts.get());
  }
  else if (mode == 2 && !region->GetProductionCuts())
  {
    // Direct HEED excludes selected delta families at response time.
    // Preserve Geant4 secondary production for every other particle.
    region->SetProductionCuts(G4ProductionCutsTable::GetProductionCutsTable()->GetDefaultProductionCuts());
  }
  region->AddRootLogicalVolume(&gas);
  return cuts;
}

void TpcHeed::verifyCut(const G4Step& step)
{
  const auto* couple = step.GetPreStepPoint()->GetMaterialCutsCouple();
  const auto* energies = G4ProductionCutsTable::GetProductionCutsTable()->GetEnergyCutsVector(idxG4ElectronCut);
  if (!couple || !energies || static_cast<std::size_t>(couple->GetIndex()) >= energies->size())
  {
    throw std::runtime_error("TPC hybrid HEED cannot verify the gas electron production cut");
  }
  const double actual = energies->at(couple->GetIndex());
  if (!std::isfinite(actual) || std::abs(actual - target) > 0.01 * target)
  {
    throw std::runtime_error("TPC hybrid HEED requires a 50 keV gas electron production cut (within 1%), got " +
                             std::to_string(actual / keV) + " keV");
  }
}
