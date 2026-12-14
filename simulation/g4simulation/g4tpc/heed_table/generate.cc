// Offline calibration builder. No Garfield++ runtime is needed for table use.
#include "Format.h"

#include <Garfield/ComponentConstant.hh>
#include <Garfield/GeometrySimple.hh>
#include <Garfield/MediumMagboltz.hh>
#include <Garfield/Random.hh>
#include <Garfield/RandomEngineRoot.hh>
#include <Garfield/Sensor.hh>
#include <Garfield/SolidBox.hh>
#include <Garfield/TrackHeed.hh>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

namespace
{
  using namespace TpcHeed::Format;
  class Payload
  {
   public:
    explicit Payload(const std::string& filename)
      : m_out(filename, std::ios::binary)
    {
      m_out.exceptions(std::ios::badbit | std::ios::failbit);
      write(magic.data(), magic.size());
      write(configuration.data(), configuration.size());
    }

    template <class T>
    void write(const T* data, std::size_t size)
    {
      m_out.write(reinterpret_cast<const char*>(data), size * sizeof(T));
      m_checksum.add(data, size * sizeof(T));
    }

    void finish()
    {
      const auto digest = m_checksum.value();
      m_out.write(reinterpret_cast<const char*>(&digest), sizeof(digest));
      m_out.close();
    }

   private:
    std::ofstream m_out;
    Checksum m_checksum;
  };

  void makeGridRow(double bg, unsigned int& cell, Payload& file, std::ofstream& summary)
  {
    const bool low = bg <= 0.3;
    const double half = low ? 7. : 12.;
    const double length = low ? 4. : 8.;
    const int tracks = low ? 100 : 200;
    Garfield::MediumMagboltz gas;
    gas.SetComposition("ar", configuration[0], "cf4", configuration[1], "ic4h10", configuration[2]);
    gas.SetTemperature(configuration[3]);
    gas.SetPressure(configuration[4]);
    Garfield::GeometrySimple geometry;
    Garfield::SolidBox box(0., 0., 0., half, half, half);
    geometry.AddSolid(&box, &gas);
    Garfield::ComponentConstant field;
    field.SetGeometry(&geometry);
    field.SetMagneticField(0., 0., configuration[5]);
    field.SetElectricField(0., 0., 0.);
    Garfield::Sensor sensor;
    sensor.AddComponent(&field);
    sensor.SetArea(-half, -half, -half, half, half, half);
    Garfield::TrackHeed tr(&sensor);
    tr.SetParticle("pi-");
    tr.SetBetaGamma(bg);
    double top = 200000.;
    if (low)
    {
      // The unmodified HEED grid gives cross-section warnings at 0.2 and 0.3.
      constexpr double me = 510998.95;
      const double ratio = me / tr.GetMass();
      top = 2 * me * bg * bg / (1 + 2 * std::hypot(1., bg) * ratio + ratio * ratio);
      tr.SetEnergyMesh(2., top, std::lround(40 * std::log10(top / 2.)));
    }
    tr.EnableMagneticField();
    tr.DisableElectricField();
    tr.EnableDeltaElectronTransport();
    tr.EnablePhotonReabsorption();
    tr.EnableCoulombScattering(false);
    tr.SetSteppingLimits(.1, 1000., .01, .01);
    const double radius = 100. * tr.GetMomentum() * 1.e-9 / (0.299792458 * configuration[5]);
    Garfield::RandomEngineRoot rng;
    for (double eta : etas)
    {
      const int first = 125510001 + 500 * cell++;
      const double w = 1. / std::cosh(eta);
      const double u = std::tanh(eta);
      const auto generate = [&](int seed)
      {
        rng.SetSeed(seed);
        Garfield::Random::SetEngine(rng);
        if (!tr.NewTrack(0., 0., 0., 0., w, 0., u))
        {
          throw std::runtime_error("could not generate HEED track");
        }
      };
      generate(first - 1);
      std::vector<Site> sites;
      std::vector<Offset> offsets;
      unsigned int high = 0;
      unsigned int tail = 0;
      unsigned int core = 0;
      double normal2 = 0.;
      double maxDeviation = 0.;
      for (int i = 0; i < tracks; ++i)
      {
        generate(first + i);
        double last = 0.;
        for (const auto& c : tr.GetClusters())
        {
          const double a = std::atan2(c.x, radius * w - c.y);
          if (!(a >= 0. && a < 3.1))
          {
            throw std::runtime_error("unexpected primary direction");
          }
          const double s = radius * a;
          last = std::max(last, s);
          if (s >= length)
          {
            continue;
          }
          const double ca = std::cos(a);
          const double sa = std::sin(a);
          const double err = 1.e4 * std::hypot(c.x - radius * w * sa, c.y - radius * w * (1 - ca), c.z - s * u);
          maxDeviation = std::max(maxDeviation, err);
          if (!(err < 10. && c.energy > 0. && std::isfinite(c.energy)))
          {
            throw std::runtime_error("invalid HEED site, deviation (um) " + std::to_string(err));
          }
          if (c.energy >= threshold)
          {
            ++high;
            continue;
          }
          tail += c.energy >= 1.e4;
          const auto begin = static_cast<uint32_t>(offsets.size());
          for (const auto& e : c.electrons)
          {
            const double dx = e.x - c.x;
            const double dy = e.y - c.y;
            const double dz = e.z - c.z;
            const double delay = e.t - c.t;
            const double plane = ca * dx + sa * dy;
            const double along = w * plane + u * dz;
            const double normal = ca * dy - sa * dx;
            const double projected = w * dz - u * plane;
            if (!(std::isfinite(along + normal + projected + delay) && delay >= -1.e-9 &&
                  std::abs(along * along + normal * normal + projected * projected - dx * dx - dy * dy - dz * dz) < 1.e-8))
            {
              throw std::runtime_error("invalid electron offset");
            }
            offsets.push_back({float(along), float(normal), float(projected), float(std::max(0., delay))});
            if (normal * normal + projected * projected <= .01)
            {
              ++core;
              normal2 += normal * normal;
            }
          }
          sites.push_back({c.energy, begin, static_cast<uint32_t>(offsets.size())});
        }
        if (last < length)
        {
          throw std::runtime_error("incomplete track");
        }
      }
      const std::array<double, 3> node{{bg, eta, tracks * length}};
      const std::array<uint32_t, 2> sizes{{uint32_t(sites.size()), uint32_t(offsets.size())}};
      file.write(node.data(), node.size());
      file.write(sizes.data(), sizes.size());
      file.write(sites.data(), sites.size());
      file.write(offsets.data(), offsets.size());
      summary << bg << ',' << eta << ',' << top << ',' << tracks << ',' << tracks * length << ',' << first
              << ',' << sites.size() << ',' << offsets.size() << ',' << tail << ',' << high << ',' << maxDeviation
              << ',' << sites.size() / node[2] << ',' << offsets.size() / node[2] << ',' << core / node[2]
              << ',' << 1.e4 * std::sqrt(normal2 / core) << std::endl;
    }
  }
}  // namespace

int main(int argc, char** argv)
{
  if (argc != 2)
  {
    throw std::invalid_argument("generate output_directory");
  }
  TpcHeed::Format::checkPlatform();
  const std::string dir(argv[1]);
  Payload file(dir + "/tpc_heed_v1.bin.partial");
  std::ofstream summary(dir + "/nodes.csv");
  summary.exceptions(std::ios::badbit | std::ios::failbit);
  summary << std::setprecision(16)
          << "beta_gamma,eta_B,mesh_top_eV,tracks,cm,first_seed,sites,electrons,sites_10_50keV,sites_ge50keV,"
          << "max_helix_error_um,sites_cm,electrons_cm,core_cm,normal_rms_um\n";
  unsigned int cell = 0;
  for (double bg : TpcHeed::Format::betaGammas)
  {
    makeGridRow(bg, cell, file, summary);
  }
  summary.close();
  file.finish();
}
