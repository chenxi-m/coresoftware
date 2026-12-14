#ifndef G4TPC_HEED_TABLE_FORMAT_H
#define G4TPC_HEED_TABLE_FORMAT_H

#include <array>
#include <cstdint>
#include <limits>
#include <stdexcept>

namespace TpcHeed::Format
{
  // v1 uses the little-endian representations checked below. No packed or
  // implementation-defined types (size_t, bool, etc.) occur in the payload.
  inline constexpr std::array<char, 8> magic{{'T', 'P', 'C', 'H', 'E', 'E', 'D', '1'}};
  inline constexpr std::array<double, 10> betaGammas{{0.2, 0.3, 0.5, 0.7, 1., 1.5, 3., 7.164854269013635, 20., 80.}};
  inline constexpr std::array<double, 3> etas{{0., 0.6, 1.2}};
  inline constexpr double threshold = 50000.;
  // Ar, CF4, iC4H10 in percent, temperature (K), pressure (Torr), B (T), threshold (eV).
  inline constexpr std::array<double, 7> configuration{{75., 20., 5., 293.15, 760., 1.4, threshold}};

  struct Site
  {
    double energy;
    uint32_t begin;
    uint32_t end;
  };

  struct Offset
  {
    float along;
    float normal;
    float projected;
    float delay;
  };

  static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559);
  static_assert(sizeof(float) == 4 && std::numeric_limits<float>::is_iec559);
  static_assert(sizeof(Site) == 16 && sizeof(Offset) == 16);

  inline void checkPlatform()
  {
    const uint32_t one = 1;
    if (*reinterpret_cast<const unsigned char*>(&one) != 1)
    {
      throw std::runtime_error("HEED v1 tables require a little-endian host");
    }
  }

  // FNV-1a catches accidental corruption. The delivery manifest also pins SHA-256.
  class Checksum
  {
   public:
    void add(const void* data, std::size_t size)
    {
      const auto* bytes = static_cast<const unsigned char*>(data);
      for (std::size_t i = 0; i < size; ++i)
      {
        m_value ^= bytes[i];
        m_value *= UINT64_C(1099511628211);
      }
    }
    uint64_t value() const { return m_value; }

   private:
    uint64_t m_value = UINT64_C(14695981039346656037);
  };
}  // namespace TpcHeed::Format

#endif
