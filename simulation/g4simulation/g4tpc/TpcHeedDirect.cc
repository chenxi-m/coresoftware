#include "TpcHeedDirect.h"

#include <Garfield/ComponentConstant.hh>
#include <Garfield/GeometrySimple.hh>
#include <Garfield/MediumMagboltz.hh>
#include <Garfield/Random.hh>
#include <Garfield/Sensor.hh>
#include <Garfield/SolidBox.hh>
#include <Garfield/TrackHeed.hh>

#include <algorithm>
#include <cmath>
#include <condition_variable>
#include <future>
#include <mutex>
#include <queue>
#include <stdexcept>
#include <thread>
#include <utility>

namespace
{
  const char* particle(const int pdg)
  {
    switch (pdg)
    {
    case 211:
      return "pi+";
    case -211:
      return "pi-";
    case 321:
      return "K+";
    case -321:
      return "K-";
    case 2212:
      return "p";
    case -2212:
      return "p-bar";
    case 13:
      return "mu-";
    case -13:
      return "mu+";
    default:
      throw std::invalid_argument("Direct HEED requires a supported charged projectile");
    }
  }

  struct Engine
  {
    std::mt19937_64 generator;
    double Draw() { return std::generate_canonical<double, 53>(generator); }
  };

  class Source
  {
   public:
    Source()
    {
      if (!gas.SetComposition("ar", 75., "cf4", 20., "ic4h10", 5.))
      {
        throw std::runtime_error("Cannot construct the TPC HEED gas");
      }
      gas.SetTemperature(293.15);
      gas.SetPressure(760.);
      geometry.AddSolid(&volume, &gas);
      component.SetGeometry(&geometry);
      sensor.AddComponent(&component);
      sensor.SetArea(-half, -half, -half, half, half, half);
      track.SetSensor(&sensor);
      track.EnableDeltaElectronTransport();
      track.EnablePhotonReabsorption();
      track.EnableMagneticField();
      track.DisableElectricField();
      track.EnableCoulombScattering(false);
      track.EnableOneStepFly(true);
    }

    void generate(const TpcHeed::Step& step, std::vector<TpcHeed::Collision>& out)
    {
      const auto& a = step.start;
      const auto& b = step.end;
      const auto& field = step.field;
      const double chord = std::hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
      const double magnitude = std::hypot(field[0], field[1], field[2]);
      if (!(chord > 0. && chord < 2. * half && std::isfinite(magnitude) &&
            step.length > 0. && step.length < 2. * half && std::isfinite(step.t0) &&
            std::isfinite(step.t1) && step.t1 >= step.t0 && step.betaGamma >= 0.2 && step.betaGamma <= 80.))
      {
        throw std::invalid_argument("Invalid TPC gas step for direct HEED");
      }
      setProjectile(step.pdg, step.betaGamma);
      component.SetMagneticField(field[0], field[1], field[2]);
      const double ux = (b[0] - a[0]) / chord;
      const double uy = (b[1] - a[1]) / chord;
      const double uz = (b[2] - a[2]) / chord;

      // OneStepFly stops at the first limit. Keep the projectile turn below
      // 0.05 rad so the requested length wins over HEED's angular limits.
      const double turn = 0.00299792458 * magnitude * step.length / (track.GetMomentum() * 1.e-9);
      if (!(turn < 1.e4))
      {
        throw std::invalid_argument("Invalid direct HEED step or field magnitude");
      }
      const int pieces = std::max(1, static_cast<int>(std::ceil(turn / 0.05)));
      const double length = step.length / pieces;
      track.SetSteppingLimits(length, 1000., .1, .1);
      for (int i = 0; i < pieces; ++i)
      {
        // Center the gas box on the step. The caller handles the detector
        // placement and accepts or rejects electron endpoints in world coordinates.
        const double offset = chord * (static_cast<double>(i) / pieces - 0.5);
        const double x = ux * offset;
        const double y = uy * offset;
        const double z = uz * offset;
        if (!track.NewTrack(x, y, z, 0., ux, uy, uz))
        {
          throw std::runtime_error("TrackHeed failed to simulate a TPC gas step");
        }
        for (const auto& site : track.GetClusters())
        {
          const double along = ux * (site.x - x) + uy * (site.y - y) + uz * (site.z - z);
          if (!(along >= -1.e-5 && along <= length + 1.e-5 && site.energy > 0. && std::isfinite(site.energy)))
          {
            throw std::runtime_error("Invalid HEED collision on a TPC gas step");
          }
          // Geant4 owns the trajectory. Translate the entire cascade onto
          // the chord, keeping relative electron offsets and arrival delays.
          const double fraction = (i + std::clamp(along / length, 0., 1.)) / pieces;
          const double dx = a[0] + ux * chord * fraction - site.x;
          const double dy = a[1] + uy * chord * fraction - site.y;
          const double dz = a[2] + uz * chord * fraction - site.z;
          const double time = step.t0 + fraction * (step.t1 - step.t0);
          out.push_back({fraction, site.energy, {}});
          auto& electrons = out.back().electrons;
          electrons.reserve(site.electrons.size());
          for (const auto& e : site.electrons)
          {
            const double delay = e.t - site.t;
            if (!(std::isfinite(e.x) && std::isfinite(e.y) && std::isfinite(e.z) &&
                  std::isfinite(delay) && delay >= -1.e-6))
            {
              throw std::runtime_error("Invalid HEED electron position or time");
            }
            electrons.push_back({e.x + dx, e.y + dy, e.z + dz, time + std::max(0., delay)});
          }
        }
      }
      std::sort(out.begin(), out.end(), [](const auto& lhs, const auto& rhs)
                { return lhs.fraction < rhs.fraction; });
    }

   private:
    void setProjectile(const int pdg, const double bg)
    {
      if (pdg == lastPdg && bg == lastBg)
      {
        return;
      }
      if (pdg != lastPdg)
      {
        track.SetParticle(particle(pdg));
      }
      track.SetBetaGamma(bg);
      // Prevent unphysical negative transfer cross sections for slow particles.
      // Limit the ordinary 2 eV to 200 keV HEED mesh by the kinematic maximum.
      constexpr double me = 510998.95;  // eV
      const double ratio = me / track.GetMass();
      const double maximum = 2. * me * bg * bg / (1. + 2. * std::hypot(1., bg) * ratio + ratio * ratio);
      const double top = std::min(2.e5, maximum);
      if (top != lastTop)
      {
        track.SetEnergyMesh(2., top, static_cast<int>(std::lround(40. * std::log10(top / 2.))));
        lastTop = top;
      }
      lastPdg = pdg;
      lastBg = bg;
    }

    Garfield::MediumMagboltz gas;
    static constexpr double half = 200.;  // cm
    Garfield::SolidBox volume{0., 0., 0., half, half, half};
    Garfield::GeometrySimple geometry;
    Garfield::ComponentConstant component;
    Garfield::Sensor sensor;
    Garfield::TrackHeed track;
    int lastPdg{};
    double lastBg{};
    double lastTop{};
  };
}  // namespace

// Garfield::Random::SetEngine replaces a thread-local generator and provides
// no way to restore it. Keep one private worker for the lifetime of this source.
// Each generate call is synchronous. Exceptions propagate via the future.
struct TpcHeed::Direct::Impl
{
  std::mutex mutex;
  std::condition_variable ready;
  std::queue<std::packaged_task<void()>> tasks;
  bool stop{false};
  std::thread worker{[this] {
    std::unique_lock<std::mutex> lock(mutex);
    for (;;)
    {
      ready.wait(lock, [this] { return stop || !tasks.empty(); });
      if (stop)
      {
        return;
      }
      auto run = std::move(tasks.front());
      tasks.pop();
      lock.unlock();
      run();
      lock.lock();
    }
  }};

  ~Impl()
  {
    {
      std::lock_guard<std::mutex> lock(mutex);
      stop = true;
    }
    ready.notify_one();
    worker.join();
  }
};

TpcHeed::Direct::Direct()
  : m_impl(std::make_unique<Impl>())
{
}

TpcHeed::Direct::~Direct() = default;

void TpcHeed::Direct::generate(const Step& step, std::mt19937_64& rng, std::vector<Collision>& out)
{
  out.clear();
  std::packaged_task<void()> job([&step, &out, seed = rng()] {
    Garfield::Random::SetEngine(Engine{std::mt19937_64(seed)});
    thread_local Source source;
    source.generate(step, out);
  });
  auto done = job.get_future();
  {
    std::lock_guard<std::mutex> lock(m_impl->mutex);
    m_impl->tasks.push(std::move(job));
  }
  m_impl->ready.notify_one();
  done.get();
}
