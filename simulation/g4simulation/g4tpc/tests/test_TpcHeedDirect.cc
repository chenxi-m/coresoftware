#include "TpcHeedDirect.h"

#include <Garfield/Random.hh>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <ctime>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>

namespace
{
  struct CallerEngine
  {
    double Draw() { return ++counter * 0.125; }
    int counter{};
  };

  using Sites = std::vector<TpcHeed::Collision>;

  bool identical(const Sites& first, const Sites& second)
  {
    if (first.size() != second.size())
    {
      return false;
    }
    for (std::size_t i = 0; i < first.size(); ++i)
    {
      const auto& a = first[i];
      const auto& b = second[i];
      if (a.fraction != b.fraction || a.energy != b.energy || a.electrons.size() != b.electrons.size())
      {
        return false;
      }
      for (std::size_t j = 0; j < a.electrons.size(); ++j)
      {
        const auto& u = a.electrons[j];
        const auto& v = b.electrons[j];
        if (u.x != v.x || u.y != v.y || u.z != v.z || u.time != v.time)
        {
          return false;
        }
      }
    }
    return true;
  }
}  // namespace

int main()
{
  Garfield::Random::SetEngine(CallerEngine{});
  assert(Garfield::Random::Draw() == 0.125);

  TpcHeed::Direct source;
  const TpcHeed::Step pion{{30., 0., 5.}, {30.5, 0., 5.}, {0., 0., 1.4}, 12., 12.02, .5, 7.164854269013635, -211};
  Sites sites;
  std::mt19937_64 rng(51);
  source.generate(pion, rng, sites);
  const auto first = sites;
  assert(!sites.empty());
  rng.seed(51);
  source.generate(pion, rng, sites);
  assert(identical(first, sites));

  std::size_t collisions = 0;
  std::size_t electrons = 0;
  std::size_t displaced = 0;
  std::size_t delayed = 0;
  double sum = 0.;
  constexpr int steps = 20000;
  const auto start = std::clock();
  for (int i = 0; i < steps; ++i)
  {
    source.generate(pion, rng, sites);
    assert(std::is_sorted(sites.begin(), sites.end(), [](const auto& a, const auto& b)
                          { return a.fraction < b.fraction; }));
    collisions += sites.size();
    for (const auto& site : sites)
    {
      assert(site.energy > 0. && std::isfinite(site.energy));
      assert(site.fraction >= 0. && site.fraction <= 1.);
      sum += site.fraction;
      const double time = pion.t0 + site.fraction * (pion.t1 - pion.t0);
      for (const auto& e : site.electrons)
      {
        assert(std::isfinite(e.x) && std::isfinite(e.y) && std::isfinite(e.z));
        assert(std::isfinite(e.time) && e.time >= time);
        ++electrons;
        displaced += std::hypot(e.y, e.z - 5.) > 0.01;
        delayed += e.time > time;
      }
    }
  }
  const double cm = steps * pion.length;
  std::cout << "Per cm, collisions " << collisions / cm << " electrons " << electrons / cm << " displaced (>0.1 mm) " << displaced / cm << " delayed " << delayed / cm << " mean fraction " << sum / collisions << std::endl;
  assert(collisions / cm > 23. && collisions / cm < 50.);
  assert(electrons / cm > 65.);
  assert(displaced && delayed);
  assert(std::abs(sum / collisions - .5) < .04);

  const auto elapsed = static_cast<double>(std::clock() - start) / CLOCKS_PER_SEC;
  std::cout << "Constant beta gamma, CPU ms/step " << 1000. * elapsed / steps << std::endl;
  auto step = pion;
  constexpr int varied = 100;
  const auto before = std::clock();
  for (int i = 0; i < varied; ++i)
  {
    step.betaGamma -= 1.e-5;
    source.generate(step, rng, sites);
  }
  const auto variedTime = static_cast<double>(std::clock() - before) / CLOCKS_PER_SEC;
  std::cout << "Varying beta gamma, CPU ms/step " << 1000. * variedTime / varied << std::endl;
  step = pion;
  step.start[2] += 200.;
  step.end[2] += 200.;
  rng.seed(51);
  source.generate(step, rng, sites);
  assert(sites.size() == first.size());
  for (std::size_t i = 0; i < first.size(); ++i)
  {
    assert(first[i].electrons.size() == sites[i].electrons.size());
    for (std::size_t j = 0; j < first[i].electrons.size(); ++j)
    {
      assert(std::abs(sites[i].electrons[j].z - first[i].electrons[j].z - 200.) < 1.e-10);
    }
  }

  step = pion;
  step.field = {0., 0., 0.};
  rng.seed(51);
  source.generate(step, rng, sites);
  assert(!identical(first, sites));

  step = pion;
  step.end = {30.6, 0., 5.8};
  step.field = {.01, -.02, 1.4};
  step.length = 1.;
  for (int pdg : {211, -211, 321, -321, 2212, -2212, 13, -13})
  {
    step.pdg = pdg;
    for (double bg : {.2, .3, 3., 80.})
    {
      step.betaGamma = bg;
      source.generate(step, rng, sites);
      std::cout << pdg << " bg " << bg << " collisions " << sites.size() << std::endl;
      assert(!sites.empty());
      assert(std::any_of(sites.begin(), sites.end(), [](const auto& site)
                         { return site.fraction > .5; }));
    }
  }
  step.pdg = 11;
  bool threw = false;
  try
  {
    source.generate(step, rng, sites);
  }
  catch (const std::invalid_argument&)
  {
    threw = true;
  }
  assert(threw && sites.empty());
  rng.seed(51);
  source.generate(pion, rng, sites);
  assert(identical(first, sites));
  assert(Garfield::Random::Draw() == 0.25);
  std::cout << "Direct HEED checks passed." << std::endl;
}
