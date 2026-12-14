#include "TpcHeedSource.h"
#ifdef G4TPC_DIRECT_HEED
#include "TpcHeedDirect.h"
#endif
#include "TpcHeedPath.h"
#include "TpcHeedTable.h"

#include <g4main/PHG4Hit.h>
#include <phfield/PHField.h>
#include <phparameter/PHParameters.h>

#include <CLHEP/Units/SystemOfUnits.h>

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace
{
  // Mass in GeV/c^2. Use the same persisted momentum for eligibility in
  // stepping and digitization, even at a table boundary after DST round trip.
  double betaGamma(const PHG4Hit& hit)
  {
    const double mass = TpcHeed::massGeV(hit.get_index_i());
    if (!mass)
    {
      return 0.;
    }
    return std::hypot(double(hit.get_px(0)), double(hit.get_py(0)), double(hit.get_pz(0))) / mass;
  }
}  // namespace

bool TpcHeed::inGas(double radius, double z, double stepStartZ,
                    double minR, double maxR, double minAbsZ, double maxAbsZ)
{
  return radius >= minR && radius <= maxR &&
         std::abs(z) >= minAbsZ && std::abs(z) <= maxAbsZ &&
         z * stepStartZ >= 0.;
}

bool TpcHeed::eligible(const PHG4Hit& hit)
{
  const double bg = betaGamma(hit);
  return bg >= Table::minBetaGamma && bg <= Table::maxBetaGamma &&
         hit.get_path_length() > 0. && std::isfinite(hit.get_path_length()) &&
         (hit.get_x(0) != hit.get_x(1) || hit.get_y(0) != hit.get_y(1) || hit.get_z(0) != hit.get_z(1));
}

TpcHeed::Role TpcHeed::roleOf(int mode, const PHG4Hit& hit)
{
  const int type = hit.get_hit_type();
  if (mode == Off && (type & 0xffff0000U) != 0x48450000U)
  {
    return Role::Deposit;
  }
  if (mode == Hybrid || mode == Microscopic)
  {
    if (type == tag(mode, Role::Deposit))
    {
      return Role::Deposit;
    }
    if (type == tag(mode, Role::Projectile) && eligible(hit))
    {
      return Role::Projectile;
    }
    if (mode == Microscopic && type == tag(mode, Role::ReplacedDelta))
    {
      return Role::ReplacedDelta;
    }
  }
  throw std::runtime_error("TPC gas-hit metadata incompatible with heed_mode. Regenerate the G4 input.");
}

void TpcHeed::checkParams(const PHParameters& params)
{
  const int mode = params.get_int_param("heed_mode");
  if (mode == Off)
  {
    return;
  }
  if ((mode != Hybrid && mode != Microscopic) || params.get_int_param("use_primary_cluster_ionization"))
  {
    throw std::invalid_argument("Select heed_mode 1 or 2 with use_primary_cluster_ionization disabled");
  }
#ifndef G4TPC_DIRECT_HEED
  if (mode == Microscopic)
  {
    throw std::invalid_argument("Direct HEED requires a build with --enable-direct-heed");
  }
#endif
  const auto matches = [&params](const char* key, double value)
  {
    return std::abs(params.get_double_param(key) - value) < 1.e-7;
  };
  if (!matches("Ar_frac", .75) || !matches("CF4_frac", .20) || !matches("isobutane_frac", .05) ||
      !matches("Ne_frac", 0.) || !matches("N2_frac", 0.) || !matches("TPC_gas_pressure", 1.))
  {
    throw std::invalid_argument("HEED v1 requires Ar/CF4/isobutane 75/20/5 at 1 atm");
  }
}

TpcHeed::Source::Source(int mode, const PHField& field, const std::string& path, unsigned int seed)
  : m_field(field)
  , m_rng(seed)
{
  if (mode == Hybrid)
  {
    const auto file = tablePath(path);
    m_table = std::make_unique<Table>(file);
    std::cout << "TPC HEED v1 loaded " << file << std::endl;
    return;
  }
#ifdef G4TPC_DIRECT_HEED
  if (mode == Microscopic && path.empty())
  {
    m_direct = std::make_unique<Direct>();
    return;
  }
#endif
  throw std::invalid_argument("Specify a HEED table file only for hybrid mode. Direct requires --enable-direct-heed.");
}

TpcHeed::Source::~Source() = default;

const std::vector<TpcHeed::Collision>& TpcHeed::Source::generate(const PHG4Hit& hit)
{
  Step step;
  step.start = {hit.get_x(0), hit.get_y(0), hit.get_z(0)};
  step.end = {hit.get_x(1), hit.get_y(1), hit.get_z(1)};
  step.length = hit.get_path_length();
  step.pdg = hit.get_index_i();
  step.betaGamma = betaGamma(hit);
  step.t0 = hit.get_t(0);
  step.t1 = hit.get_t(1);
  double point[4]{};
  for (int k = 0; k < 3; ++k)
  {
    point[k] = 0.5 * (step.start[k] + step.end[k]) * CLHEP::cm;
  }
  point[3] = 0.5 * (step.t0 + step.t1) * CLHEP::ns;
  double field[6]{};
  m_field.GetFieldValue(point, field);
  double dot = 0.;
  double length2 = 0.;
  for (int k = 0; k < 3; ++k)
  {
    step.field[k] = field[k] / CLHEP::tesla;
    const double d = step.end[k] - step.start[k];
    dot += d * step.field[k];
    length2 += d * d;
  }
  if (m_table)
  {
    const double magnitude = std::hypot(step.field[0], step.field[1], step.field[2]);
    if (!(magnitude >= 1.2 && magnitude <= 1.6))
    {
      throw std::runtime_error("Local field outside the 1.4 T HEED template range (1.2 to 1.6 T)");
    }
    if (!m_warnedAngle && std::abs(dot) > std::tanh(Table::maxEta) * magnitude * std::sqrt(length2))
    {
      std::cerr << "TPC HEED using the outermost inclination template for |eta_B| > 1.2" << std::endl;
      m_warnedAngle = true;
    }
    m_table->generate(step, m_rng, m_collisions);
  }
#ifdef G4TPC_DIRECT_HEED
  else
  {
    m_direct->generate(step, m_rng, m_collisions);
  }
#endif
  return m_collisions;
}
