// Run in separate processes with arguments 0 (legacy), 1 (hybrid), 2 (direct).
#include "../TpcHeedCuts.h"

#include <Geant4/FTFP_BERT.hh>
#include <Geant4/G4Box.hh>
#include <Geant4/G4DynamicParticle.hh>
#include <Geant4/G4Electron.hh>
#include <Geant4/G4LogicalVolume.hh>
#include <Geant4/G4Material.hh>
#include <Geant4/G4MaterialCutsCouple.hh>
#include <Geant4/G4NistManager.hh>
#include <Geant4/G4PVPlacement.hh>
#include <Geant4/G4PionPlus.hh>
#include <Geant4/G4ProductionCuts.hh>
#include <Geant4/G4ProductionCutsTable.hh>
#include <Geant4/G4Region.hh>
#include <Geant4/G4RunManager.hh>
#include <Geant4/G4Step.hh>
#include <Geant4/G4StepLimiterPhysics.hh>
#include <Geant4/G4StepPoint.hh>
#include <Geant4/G4SystemOfUnits.hh>
#include <Geant4/G4Track.hh>
#include <Geant4/G4UserLimits.hh>
#include <Geant4/G4VUserDetectorConstruction.hh>

#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

namespace
{
  class Detector final : public G4VUserDetectorConstruction
  {
   public:
    explicit Detector(int mode)
      : m_mode(mode)
    {
    }

    G4VPhysicalVolume* Construct() override
    {
      auto* nist = G4NistManager::Instance();
      auto* material = new G4Material("Gas", 2.09801 * mg / cm3, 4, kStateGas);
      // 75% Ar, 20% CF4 and 5% isobutane, by volume.
      material->AddElement(nist->FindOrBuildElement("Ar"), 15);
      material->AddElement(nist->FindOrBuildElement("C"), 8);
      material->AddElement(nist->FindOrBuildElement("F"), 16);
      material->AddElement(nist->FindOrBuildElement("H"), 10);
      world = new G4LogicalVolume(new G4Box("world", 10 * cm, 10 * cm, 10 * cm), material, "world");
      gas = new G4LogicalVolume(new G4Box("gas", 5 * cm, 5 * cm, 5 * cm), material, "gas");
      new G4PVPlacement(nullptr, {}, gas, "gas", world, false, 0);
      m_cuts = TpcHeed::configureGas(*gas, m_mode);
      return new G4PVPlacement(nullptr, {}, world, "world", nullptr, false, 0);
    }

    G4LogicalVolume* gas = nullptr;
    G4LogicalVolume* world = nullptr;

   private:
    int m_mode;
    std::unique_ptr<G4ProductionCuts> m_cuts;
  };

  void checkVolume(const G4LogicalVolume& volume, bool hybrid)
  {
    const auto* couple = volume.GetMaterialCutsCouple();
    const auto* table = G4ProductionCutsTable::GetProductionCutsTable();
    const auto energy = table->GetEnergyCutsVector(idxG4ElectronCut)->at(couple->GetIndex());
    std::cout << volume.GetName() << " actual electron cut " << energy / keV << " keV\n";
    G4Step step;
    step.GetPreStepPoint()->SetMaterialCutsCouple(couple);
    bool accepted = true;
    try
    {
      TpcHeed::verifyCut(step);
    }
    catch (const std::runtime_error&)
    {
      accepted = false;
    }
    if (accepted != hybrid || (!hybrid && energy >= 5 * keV))
    {
      throw std::runtime_error("Unexpected material-specific cut");
    }
  }
}  // namespace

int main(int argc, char** argv)
{
  const int mode = argc == 2 ? std::stoi(argv[1]) : 1;
  G4RunManager manager;
  auto* detector = new Detector(mode);
  auto* physics = new FTFP_BERT(0);
  physics->RegisterPhysics(new G4StepLimiterPhysics());
  physics->SetCutsWithDefault();
  manager.SetUserInitialization(physics);
  manager.SetUserInitialization(detector);
  manager.Initialize();
  manager.BeamOn(0);
  checkVolume(*detector->world, false);
  checkVolume(*detector->gas, mode == 1);
  const bool separate = detector->gas->GetRegion()->GetName() == "REGION_TPCGAS";
  if (separate != (mode != 0))
  {
    throw std::runtime_error("Unexpected gas region");
  }
  const std::unique_ptr<G4UserLimits> limits(TpcHeed::makeHybridLimits(5 * mm));
  G4Track electron(new G4DynamicParticle(G4Electron::Definition(), {1, 0, 0}, MeV), 0, {});
  G4Track pion(new G4DynamicParticle(G4PionPlus::Definition(), {1, 0, 0}, GeV), 0, {});
  if (limits->GetMaxAllowedStep(electron) != 0.05 * mm || limits->GetMaxAllowedStep(pion) != 5 * mm)
  {
    throw std::runtime_error("Unexpected step limit");
  }
}
