#include "TpcHeedSource.h"

#include <g4main/PHG4Hitv1.h>
#include <phparameter/PHParameters.h>

#include <stdexcept>

namespace
{
  void check(bool ok)
  {
    if (!ok)
    {
      throw std::runtime_error("TPC HEED source routing failed");
    }
  }

  template <class Test>
  void mustReject(Test test)
  {
    try
    {
      test();
    }
    catch (const std::exception&)
    {
      return;
    }
    throw std::runtime_error("Accepted incompatible HEED metadata");
  }
}  // namespace

int main()
{
  using namespace TpcHeed;
  // A proton deposit in a hybrid event reached the end plane. The
  // single-precision gas-hit coordinate rounded above the double limit.
  constexpr double endPlane = 102.605;
  const auto active = [](double z, double start)
  {
    return inGas(32., z, start, 21.6, 76.4, 0.28, endPlane);
  };
  check(active(endPlane, 101.96));
  check(active(-endPlane, -101.96));
  check(!active(static_cast<float>(endPlane), 101.96));
  check(!active(-static_cast<float>(endPlane), -101.96));
  check(!active(0.1, 1.));
  check(!active(1., -1.));
  check(!inGas(20., 1., 1., 21.6, 76.4, 0.28, endPlane));
  check(!inGas(77., 1., 1., 21.6, 76.4, 0.28, endPlane));
  PHG4Hitv1 hit;
  check(roleOf(Off, hit) == Role::Deposit);
  mustReject([&] { roleOf(Hybrid, hit); });
  hit.set_x(0, 30.F);
  hit.set_x(1, 30.5F);
  hit.set_y(0, 0.F);
  hit.set_y(1, 0.F);
  hit.set_z(0, 10.F);
  hit.set_z(1, 10.F);
  hit.set_path_length(0.5F);
  hit.set_px(0, 1.F);
  hit.set_py(0, 0.F);
  hit.set_pz(0, 0.F);
  hit.set_hit_type(tag(Hybrid, Role::Projectile));
  for (int pdg : {-211, 211, -321, 321, -2212, 2212, -13, 13})
  {
    hit.set_index_i(pdg);
    check(roleOf(Hybrid, hit) == Role::Projectile);
  }
  mustReject([&] { roleOf(Microscopic, hit); });
  mustReject([&] { roleOf(Off, hit); });
  hit.set_index_i(211);
  hit.set_px(0, 15.F);
  check(!eligible(hit));
  hit.set_px(0, 0.01F);
  check(!eligible(hit));
  hit.set_index_i(11);
  check(!eligible(hit));
  mustReject([&] { roleOf(Hybrid, hit); });
  hit.set_hit_type(tag(Hybrid, Role::Deposit));
  check(roleOf(Hybrid, hit) == Role::Deposit);
  hit.set_hit_type(tag(Microscopic, Role::Deposit));
  check(roleOf(Microscopic, hit) == Role::Deposit);
  hit.set_hit_type(tag(Microscopic, Role::ReplacedDelta));
  check(roleOf(Microscopic, hit) == Role::ReplacedDelta);
  mustReject([&] { roleOf(Hybrid, hit); });

  PHParameters params("TPC");
  params.set_int_param("heed_mode", Off);
  checkParams(params);
  params.set_int_param("heed_mode", Hybrid);
  params.set_int_param("use_primary_cluster_ionization", 0);
  // Both HEED sources have fixed gas temperatures and need no Geant4 temperature override.
  params.set_double_param("TPC_gas_pressure", 1.);
  params.set_double_param("Ar_frac", .75);
  params.set_double_param("CF4_frac", .2);
  params.set_double_param("isobutane_frac", .05);
  params.set_double_param("Ne_frac", 0.);
  params.set_double_param("N2_frac", 0.);
  checkParams(params);
  params.set_int_param("heed_mode", Microscopic);
#ifdef G4TPC_DIRECT_HEED
  checkParams(params);
#else
  mustReject([&] { checkParams(params); });
#endif
  params.set_int_param("heed_mode", Hybrid);
  params.set_double_param("TPC_gas_pressure", .95);
  mustReject([&] { checkParams(params); });
  params.set_double_param("TPC_gas_pressure", 1.);
  params.set_double_param("Ar_frac", .70);
  mustReject([&] { checkParams(params); });
  params.set_double_param("Ar_frac", .75);
  params.set_int_param("use_primary_cluster_ionization", 1);
  mustReject([&] { checkParams(params); });
  return 0;
}
