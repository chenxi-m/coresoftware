#include "TpcHeedTable.h"

#include "heed_table/Format.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <utility>

namespace TpcHeed
{
  namespace
  {
    using Vec = std::array<double, 3>;

    Vec unit(Vec v)
    {
      const double length = std::hypot(v[0], v[1], v[2]);
      if (!(length > 0. && std::isfinite(length)))
      {
        throw std::invalid_argument("HEED requires finite nonzero step direction and field");
      }
      for (double& x : v)
      {
        x /= length;
      }
      return v;
    }

    Vec cross(const Vec& a, const Vec& b)
    {
      return {{a[1] * b[2] - a[2] * b[1],
               a[2] * b[0] - a[0] * b[2],
               a[0] * b[1] - a[1] * b[0]}};
    }

    template <std::size_t N>
    std::pair<std::size_t, double> bracket(const std::array<double, N>& grid, double value, bool logarithmic)
    {
      const double x = std::clamp(value, grid.front(), grid.back());
      const auto upper = std::upper_bound(grid.begin(), grid.end() - 1, x);
      const std::size_t i = upper - grid.begin() - 1;
      const double weight = logarithmic ? std::log(x / grid[i]) / std::log(grid[i + 1] / grid[i])
                                        : (x - grid[i]) / (grid[i + 1] - grid[i]);
      return {i, weight};
    }
  }  // namespace

  struct Table::Data
  {
    struct Cell
    {
      double rate{};
      std::vector<Format::Site> sites;
      std::vector<Format::Offset> offsets;
    };
    std::array<std::array<Cell, Format::etas.size()>, Format::betaGammas.size()> cells;

    explicit Data(const std::string& path)
    {
      static_assert(Format::betaGammas.front() == Table::minBetaGamma &&
                    Format::betaGammas.back() == Table::maxBetaGamma &&
                    Format::etas.back() == Table::maxEta);
      Format::checkPlatform();
      std::ifstream input(path, std::ios::binary | std::ios::ate);
      const auto check = [&path](bool ok, const char* where)
      {
        if (!ok)
        {
          throw std::runtime_error("HEED table " + path + " invalid at " + where);
        }
      };
      const std::streamoff size = input.tellg();
      check(size > 8 && size <= 512 * 1024 * 1024, "file size or open");
      input.seekg(0);
      std::uint64_t remaining = size - sizeof(std::uint64_t);
      Format::Checksum checksum;
      const auto read = [&](auto& data)
      {
        const std::size_t n = data.size() * sizeof(*data.data());
        check(n <= remaining && input.read(reinterpret_cast<char*>(data.data()), n), "payload read");
        remaining -= n;
        checksum.add(data.data(), n);
      };

      auto magic = Format::magic;
      auto config = Format::configuration;
      read(magic);
      read(config);
      check(magic == Format::magic && config == Format::configuration, "version or configuration");
      for (std::size_t i = 0; i < cells.size(); ++i)
      {
        for (std::size_t j = 0; j < cells[i].size(); ++j)
        {
          Cell& cell = cells[i][j];
          std::array<double, 3> node{};
          std::array<uint32_t, 2> sizes{};
          read(node);
          read(sizes);
          check(node[0] == Format::betaGammas[i] && node[1] == Format::etas[j] &&
                    std::isfinite(node[2]) && node[2] > 0., "grid");
          check(sizes[0] > 0 && sizes[1] > 0 &&
                    uint64_t(sizes[0]) * sizeof(Format::Site) + uint64_t(sizes[1]) * sizeof(Format::Offset) <= remaining,
                "cell size");
          cell.rate = sizes[0] / node[2];
          check(cell.rate > 0. && cell.rate < 5000., "collision rate");
          cell.sites.resize(sizes[0]);
          cell.offsets.resize(sizes[1]);
          read(cell.sites);
          read(cell.offsets);
          uint32_t cursor = 0;
          for (const auto& site : cell.sites)
          {
            check(site.energy > 0. && site.energy < Format::threshold &&
                      site.begin == cursor && site.end >= cursor && site.end <= sizes[1],
                  "collision");
            cursor = site.end;
          }
          check(cursor == sizes[1], "electron count");
          for (const auto& e : cell.offsets)
          {
            check(std::isfinite(e.along) && std::isfinite(e.normal) && std::isfinite(e.projected) &&
                      std::isfinite(e.delay) && e.delay >= 0., "electron");
          }
        }
      }
      uint64_t digest{};
      check(remaining == 0 && input.read(reinterpret_cast<char*>(&digest), sizeof(digest)) &&
                digest == checksum.value(), "checksum or trailing bytes");
    }
  };

  Table::Table(const std::string& path)
    : m_data(std::make_unique<Data>(path))
  {
  }

  Table::~Table() = default;

  void Table::generate(const Step& step, std::mt19937_64& rng, std::vector<Collision>& out) const
  {
    out.clear();
    if (!(step.length > 0. && std::isfinite(step.length) &&
          step.betaGamma > 0. && std::isfinite(step.betaGamma) &&
          std::isfinite(step.t0) && std::isfinite(step.t1) && step.t1 >= step.t0))
    {
      throw std::invalid_argument("invalid HEED step length, beta*gamma or timing");
    }
    const double mass = massGeV(step.pdg);
    if (mass <= 0.)
    {
      throw std::invalid_argument("unsupported HEED projectile");
    }
    // A low-speed step can borrow a transfer from the faster neighboring
    // template that exceeds the free-electron limit at the actual speed.
    // Above beta*gamma = 0.3 this limit exceeds 50 keV for every supported mass.
    double maxTransfer = Format::threshold;
    if (step.betaGamma < .3)
    {
      constexpr double me = 510998.95;  // eV
      const double ratio = me / (mass * 1.e9);
      const double bg = step.betaGamma;
      maxTransfer = 2. * me * bg * bg / (1. + 2. * std::hypot(1., bg) * ratio + ratio * ratio);
    }
    const Vec chord{{step.end[0] - step.start[0], step.end[1] - step.start[1], step.end[2] - step.start[2]}};
    const Vec tangent = unit(chord);
    const Vec field = unit(step.field);
    const double cosine = field[0] * tangent[0] + field[1] * tangent[1] + field[2] * tangent[2];
    const double eta = std::atanh(std::min(std::abs(cosine), std::tanh(maxEta)));
    Vec normal = cross(field, tangent);
    if (std::hypot(normal[0], normal[1], normal[2]) < 1.e-12)
    {
      // Exactly axial tracks have no preferred transverse direction.
      normal = cross(std::abs(tangent[0]) < .9 ? Vec{{1., 0., 0.}} : Vec{{0., 1., 0.}}, tangent);
    }
    normal = unit(normal);
    // Reflect the cascade across the plane perpendicular to B for negative eta.
    const Vec projected = cosine >= 0. ? cross(tangent, normal) : cross(normal, tangent);
    const auto [ib, b] = bracket(Format::betaGammas, step.betaGamma, true);
    const auto [ia, a] = bracket(Format::etas, eta, false);

    // Superpose four Poisson processes. Weight whole cascades by their
    // collision rates so that interpolating the rate also interpolates yield.
    const auto& grid = m_data->cells;
    const std::array<const Data::Cell*, 4> cells{{&grid[ib][ia], &grid[ib + 1][ia],
                                                 &grid[ib][ia + 1], &grid[ib + 1][ia + 1]}};
    std::array<double, 4> cumulative{{(1. - b) * (1. - a), b * (1. - a), (1. - b) * a, b * a}};
    double rate = 0.;
    for (std::size_t i = 0; i < cells.size(); ++i)
    {
      rate += cumulative[i] * cells[i]->rate;
      cumulative[i] = rate;
    }
    const double mean = step.length * rate;
    if (!(mean > 0. && mean <= 1.e6))
    {
      throw std::invalid_argument("HEED step outside supported collision count range");
    }
    const int count = std::poisson_distribution<int>(mean)(rng);
    out.reserve(count);
    std::uniform_real_distribution<double> uniform;
    for (int i = 0; i < count; ++i)
    {
      const double choice = uniform(rng) * rate;
      const auto it = std::upper_bound(cumulative.begin(), cumulative.end() - 1, choice);
      const auto& cell = *cells[it - cumulative.begin()];
      const auto& site = cell.sites[std::uniform_int_distribution<std::size_t>(0, cell.sites.size() - 1)(rng)];
      if (site.energy > maxTransfer)
      {
        continue;  // Thin the Poisson process without replacing the collision.
      }
      const double f = uniform(rng);
      Collision& collision = out.emplace_back(Collision{f, site.energy, {}});
      collision.electrons.reserve(site.end - site.begin);
      const double time = step.t0 + f * (step.t1 - step.t0);
      for (uint32_t j = site.begin; j < site.end; ++j)
      {
        const auto& e = cell.offsets[j];
        const auto position = [&](std::size_t k)
        {
          return step.start[k] + f * chord[k] + e.along * tangent[k] +
                 e.normal * normal[k] + e.projected * projected[k];
        };
        collision.electrons.push_back({position(0), position(1), position(2), time + e.delay});
      }
    }
    std::sort(out.begin(), out.end(), [](const Collision& lhs, const Collision& rhs)
              { return lhs.fraction < rhs.fraction; });
  }
}  // namespace TpcHeed
