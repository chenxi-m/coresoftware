#include "TpcHeedTable.h"

#include "heed_table/Format.h"

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unistd.h>

namespace
{
  using namespace TpcHeed;

  void check(bool ok, const char* message)
  {
    if (!ok)
    {
      throw std::runtime_error(message);
    }
  }

  template <class Func>
  void mustThrow(Func run)
  {
    try
    {
      run();
    }
    catch (const std::exception&)
    {
      return;
    }
    throw std::runtime_error("expected an exception");
  }

  struct Fixture
  {
    std::string path;
    Fixture()
    {
      const char* dir = std::getenv("TMPDIR");
      path = std::string(dir ? dir : ".") + "/test-heed-XXXXXX";
      const int fd = mkstemp(path.data());
      check(fd >= 0, "cannot make test file");
      close(fd);
    }
    ~Fixture() { std::remove(path.c_str()); }

    void write(bool corruptDigest = false, bool corruptIndex = false)
    {
      using namespace Format;
      std::ofstream stream(path, std::ios::binary);
      stream.exceptions(std::ios::failbit | std::ios::badbit);
      Checksum sum;
      const auto put = [&](const auto& data)
      {
        const auto bytes = data.size() * sizeof(*data.data());
        stream.write(reinterpret_cast<const char*>(data.data()), bytes);
        sum.add(data.data(), bytes);
      };
      put(magic);
      put(configuration);
      for (double bg : betaGammas)
      {
        for (double eta : etas)
        {
          // Rates of 20 or 60 per cm and distinguishable energy labels.
          put(std::array<double, 3>{{bg, eta, bg < 1. ? 1. / 20. : 1. / 60.}});
          put(std::array<uint32_t, 2>{{1, 2}});
          const double energy = bg == .3 ? 44800. : 100. + bg + 10. * eta;
          put(std::array<Site, 1>{{{energy, 0, corruptIndex ? 3U : 2U}}});
          put(std::array<Offset, 2>{{{0., 0., 0., 0.}, {.125, .25, .5, 1.}}});
        }
      }
      const uint64_t digest = sum.value() ^ uint64_t(corruptDigest);
      stream.write(reinterpret_cast<const char*>(&digest), sizeof(digest));
      stream.close();
    }
  };

  Step track(double bg, double eta)
  {
    return {{0., 0., 0.}, {1. / std::cosh(eta), 0., std::tanh(eta)},
            {0., 0., 1.4}, 2., 3., 1., bg, -211};
  }

  void slowProjectile(const Table& table)
  {
    // At beta*gamma = .21 the 44.8 keV template exceeds the pion maximum
    // (44.735 keV) but lies below the proton maximum (45.020 keV).
    Step step = track(.21, 0.);
    std::mt19937_64 rng(42);
    std::vector<Collision> sites;
    int pions = 0, protons = 0, energetic = 0;
    for (int i = 0; i < 1000; ++i)
    {
      step.pdg = -211;
      table.generate(step, rng, sites);
      for (const auto& site : sites)
      {
        ++pions;
        check(site.energy < 44735., "unphysical transfer to slow pion");
      }
      step.pdg = 2212;
      table.generate(step, rng, sites);
      for (const auto& site : sites)
      {
        ++protons;
        energetic += site.energy == 44800.;
      }
    }
    const double above = 20000. * std::log(.21 / .2) / std::log(.3 / .2);
    check(std::abs(pions - (20000. - above)) < 1000. && std::abs(protons - 20000) < 1000 &&
              std::abs(energetic - above) < 400., "mass-dependent Poisson thinning");
    step.pdg = 11;
    mustThrow([&] { table.generate(step, rng, sites); });
  }

  void synthetic()
  {
    Fixture file;
    mustThrow([&] { Table table(file.path); });
    file.write(true);
    mustThrow([&] { Table table(file.path); });
    file.write(false, true);
    mustThrow([&] { Table table(file.path); });
    file.write();
    Table table(file.path);
    slowProjectile(table);
    std::mt19937_64 rng(4);
    std::vector<Collision> up, down;
    Step step = track(3., .6);
    std::mt19937_64 mirror(rng);
    table.generate(step, rng, up);
    table.generate(track(3., -.6), mirror, down);
    check(!up.empty() && up.size() == down.size(), "mirrored count");
    double previous = 0.;
    for (std::size_t i = 0; i < up.size(); ++i)
    {
      const auto& c = up[i];
      check(c.fraction >= previous && c.fraction < 1., "collision fraction");
      previous = c.fraction;
      check(c.energy == 109. && c.electrons.size() == 2 && down[i].electrons.size() == 2, "site");
      const auto& a = c.electrons[0];
      const auto& b = c.electrons[1];
      const auto& other = down[i].electrons[1];
      check(a.x == c.fraction * step.end[0] && a.z == c.fraction * step.end[2] &&
                a.time == 2. + c.fraction && b.time == a.time + 1., "chord placement");
      check(b.x == other.x && b.z == -other.z && b.y == other.y, "reflection");
      check(std::abs(b.x - a.x - .125 * step.end[0] + .5 * step.end[2]) < 1.e-12 &&
                std::abs(b.z - a.z - .125 * step.end[2] - .5 * step.end[0]) < 1.e-12 &&
                b.y == .25, "local axes");
    }
    step = track(100., 2.);
    table.generate(step, rng, up);
    check(!up.empty() && up.front().energy == 192., "upper clamp");
    step.end = {0., 0., 1.};
    table.generate(step, rng, up);
    check(!up.empty() && std::isfinite(up.front().electrons[1].x), "parallel field");
    step.field = {};
    mustThrow([&] { table.generate(step, rng, up); });
    check(up.empty(), "clear old output");
    step = track(-1., .6);
    mustThrow([&] { table.generate(step, rng, up); });
    step = track(std::sqrt(.7), .3);
    int count = 0;
    int upperBg = 0;
    int upperEta = 0;
    for (int i = 0; i < 1000; ++i)
    {
      table.generate(step, rng, up);
      for (const auto& c : up)
      {
        ++count;
        upperBg += std::abs(c.energy - std::round(c.energy)) < 1.e-9;
        upperEta += c.energy > 105.;
      }
    }
    check(std::abs(count - 40000) < 1600 && std::abs(upperBg - 30000) < 1400 &&
              std::abs(upperEta - 20000) < 1200, "interpolation by rate");
  }

  void real(const std::string& path)
  {
    Table table(path);
    std::mt19937_64 rng(56312);
    std::vector<Collision> collisions;
    std::cout << "beta_gamma,eta_B,cm,sites_cm,electrons_cm,core_cm,normal_rms_um\n";
    for (double bg : Format::betaGammas)
    {
      for (double eta : Format::etas)
      {
        const Step step = track(bg, eta);
        const double w = step.end[0];
        const double u = step.end[2];
        int sites = 0, electrons = 0, core = 0;
        double normal2 = 0.;
        constexpr double cm = 2000.;
        for (int i = 0; i < cm; ++i)
        {
          table.generate(step, rng, collisions);
          for (const auto& c : collisions)
          {
            ++sites;
            check(c.energy > 0. && c.energy < Format::threshold, "transfer");
            for (const auto& e : c.electrons)
            {
              ++electrons;
              check(e.time >= step.t0 + c.fraction * (step.t1 - step.t0), "causality");
              if (std::hypot(e.y, w * e.z - u * e.x) <= .1)
              {
                ++core;
                normal2 += e.y * e.y;
              }
            }
          }
        }
        check(sites > 0 && electrons > core && core > 0 && normal2 > 0., "nontrivial spatial distribution");
        std::cout << bg << ',' << eta << ',' << cm << ',' << sites / cm << ',' << electrons / cm
                  << ',' << core / cm << ',' << 1.e4 * std::sqrt(normal2 / core) << '\n';
      }
    }
  }
}  // namespace

int main(int argc, char** argv)
{
  synthetic();
  if (argc == 2)
  {
    real(argv[1]);
  }
}
