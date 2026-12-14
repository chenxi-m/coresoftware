#ifndef G4TPC_TPCHEEDTYPES_H
#define G4TPC_TPCHEEDTYPES_H

#include <array>
#include <vector>

namespace TpcHeed
{
  // Projectile mass in GeV/c². A zero marks an unsupported species.
  inline double massGeV(int pdg)
  {
    switch (pdg)
    {
    case 211:
    case -211: return 0.13957039;
    case 321:
    case -321: return 0.493677;
    case 2212:
    case -2212: return 0.938272088;
    case 13:
    case -13: return 0.105658376;
    default: return 0.;
    }
  }

  // Coordinates in cm, field in tesla and times in ns.
  struct Step
  {
    std::array<double, 3> start{};
    std::array<double, 3> end{};
    std::array<double, 3> field{};
    double t0{};
    double t1{};
    double length{};
    double betaGamma{};
    int pdg{};
  };

  struct Electron
  {
    double x{};
    double y{};
    double z{};
    double time{};
  };

  struct Collision
  {
    double fraction{};
    double energy{};  // transfer in eV
    std::vector<Electron> electrons;
  };
}  // namespace TpcHeed

#endif
