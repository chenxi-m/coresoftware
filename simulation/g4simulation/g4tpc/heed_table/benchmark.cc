// Linux standalone benchmark. Excludes drift, Geant4 and all event I/O.
#include "TpcHeedTable.h"

#include <sys/resource.h>

#include <chrono>
#include <cmath>
#include <ctime>
#include <iostream>
#include <stdexcept>

namespace
{
  struct Timer
  {
    using Clock = std::chrono::steady_clock;
    Clock::time_point wall = Clock::now();
    std::clock_t cpu = std::clock();
    double wallMs() const { return std::chrono::duration<double, std::milli>(Clock::now() - wall).count(); }
    double cpuMs() const { return 1000. * (std::clock() - cpu) / CLOCKS_PER_SEC; }
  };

  long peakKiB()
  {
    rusage usage{};
    if (getrusage(RUSAGE_SELF, &usage))
    {
      throw std::runtime_error("getrusage");
    }
    return usage.ru_maxrss;
  }
}  // namespace

int main(int argc, char** argv)
{
  std::cout << "baseline_KiB=" << peakKiB() << '\n';
  if (argc != 2)
  {
    return 0;
  }
  const Timer startup;
  const TpcHeed::Table table(argv[1]);
  const double loadCpu = startup.cpuMs();
  const double loadWall = startup.wallMs();
  std::cout << "loaded_KiB=" << peakKiB() << " load_cpu_ms=" << loadCpu << " load_wall_ms=" << loadWall << '\n';
  constexpr int steps = 100000;
  constexpr double length = .5;
  constexpr double cm = steps * length;
  std::vector<TpcHeed::Collision> sites;
  for (const double eta : {0., .6, 1.2})
  {
    std::mt19937_64 rng(51);
    const TpcHeed::Step step{{30., 0., 5.}, {30. + length / std::cosh(eta), 0., 5. + length * std::tanh(eta)},
                             {0., 0., 1.4}, 12., 12.02, length, 7.164854269013635, -211};
    table.generate(step, rng, sites);
    std::size_t n = 0;
    const Timer timer;
    for (int i = 0; i < steps; ++i)
    {
      table.generate(step, rng, sites);
      n += sites.size();
    }
    const double cpu = timer.cpuMs();
    const double wall = timer.wallMs();
    std::cout << "eta=" << eta << " steps=" << steps << " cm=" << cm << " sites_cm=" << n / cm
              << " cpu_us_cm=" << 1000. * cpu / cm << " wall_us_cm=" << 1000. * wall / cm
              << " peak_KiB=" << peakKiB() << '\n';
  }
}
