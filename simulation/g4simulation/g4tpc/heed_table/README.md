# Spatial HEED pilot table for TPC gas

This calibration models the ionization from collisions transferring less than
50 keV, before drifting or amplifying the electrons. The binary contains
complete simulated cascades grouped by projectile speed and inclination. The
offline generator needs Garfield++. The sampler uses C++17 alone.

## Locate the calibration

Hybrid initialization uses the first configured location in this order.

1. An explicit local file path supplied to the source.
2. The file named by `SPHENIX_TPC_HEED_TABLE`.
3. `$CALIBRATIONROOT/TPC/HEED/v1/tpc_heed_v1.bin`.

The third location follows the TPC calibration directory convention and is
reserved for a future installation. The ana.581 release has no bundled HEED
table. For a pilot, set `export SPHENIX_TPC_HEED_TABLE="$out/tpc_heed_v1.bin"`
after generating the file or pass its path explicitly. Empty settings are
skipped. A configured location with a missing, unreadable or incompatible
file stops initialization. The reader never downloads or installs anything.
Direct HEED needs no calibration table.

## Generate and check

From the g4tpc source directory on an sPHENIX analysis host, choose a fresh
absolute output directory in project storage. The generator uses ana.581,
one process and the first seed recorded in each row of `nodes.csv`. A
discarded warmup precedes each seed range. The manifest records source
and payload hashes. Store the binary with its manifest, node summary and
generation log outside git.

```bash
out=/absolute/path/to/fresh/output
bash heed_table/build.sh "$out"
g++ -std=c++17 -O2 -Wall -Wextra -Werror -Wshadow -I. \
  TpcHeedTable.cc tests/test_TpcHeedTable.cc -o "$out/test"
TMPDIR="$out" nice -n 12 "$out/test" "$out/tpc_heed_v1.bin" > "$out/sample.csv"
OPENBLAS_NUM_THREADS=1 python3 -B heed_table/check_sampling.py "$out" > "$out/closure.csv"
g++ -std=c++17 -O2 -I. TpcHeedTable.cc heed_table/benchmark.cc -o "$out/benchmark"
nice -n 12 "$out/benchmark"
nice -n 12 "$out/benchmark" "$out/tpc_heed_v1.bin"
```

The no-argument test uses a small fixture to check the loader, rotations,
reflection, clipping, correlated electron positions, timing and rate-weighted
interpolation. Passing a binary path adds a scan of 2,000 cm per grid node.
The NumPy check compares the sampled sums with the stored distribution.
For any site contribution x, the expected sum per cm is Σx / L and the
variance of its measured rate in a sample of length S is Σx² / (L S), where
L is the training length. This compound Poisson variance treats all electrons
from one collision together. Each row of `closure.csv` expresses the difference
in units of this sampling error. A six-standard-error limit catches gross
implementation mistakes. Finite training statistics and physical model
uncertainty require independent validation.

The standalone timing program reports process peak RSS in KiB (Linux), table
load time and sampling time. Each angle uses 100,000 steps of 0.5 cm for a
1 GeV/c pion. File caching affects startup time. These measurements exclude
Geant4, transport to the pads, electronics and event I/O.

## Calibration scope

- Ar/CF4/isobutane 75/20/5 by volume, 293.15 K and 760 Torr. Uniform
  +1.4 T along z, zero electric field for ionization. HEED transports delta
  electrons and reabsorbs photons. Primary Coulomb scattering is disabled.
- Negative pion templates at βγ = 0.2, 0.3, 0.5, 0.7, 1, 1.5, 3,
  7.164854269013635, 20 and 80. The same table serves supported singly
  charged projectiles at equal βγ. The direct mode can test that approximation.
- At each speed, |η_B| = 0, 0.6 and 1.2, with η_B = atanh(T · B̂) for unit
  direction T. Direction follows the local field while the cascade library
  fixes its magnitude at 1.4 T. The sampler clips both grid coordinates to
  their outer nodes. The integration selects an energy-deposit fallback
  outside the βγ range.
- For βγ of 0.2 and 0.3, each node uses the first 4 cm of 100 tracks in a
  14 cm cube. The numerical energy mesh ends at the kinematic maximum for
  a pion scattering from a free electron. Other nodes use the first 8 cm
  of 200 tracks in a 24 cm cube and the default HEED mesh ending at 200 keV.
  Primaries start at the center. Secondary escape and the small sample of
  energetic sites limit the tails. The mesh endpoint differs from the 50 keV
  split used to accept collisions.
- The pilot covers 40,800 cm in 5,400 tracks. It stores 3,058,690 collisions
  and 8,572,148 returned electrons in 186,094,440 bytes. Only 1,340 retained
  sites have transfers of at least 10 keV. The pilot SHA-256 is
  `72122d6042277c48d347f910cb1d15765b1d34fed19f4321e6c4c7396974feb7`.

## Sampling and coordinates

Each grid node contains an empirical rate (retained sites divided by training
length). Bilinear weights in log(βγ) and |η_B| multiply these four neighboring
rates. The total rate times the Geant4 path length gives the Poisson mean.
Each sampled site draws a node proportionally to its weighted rate, then a
uniform site from that node.

At low speed, the faster neighboring node can contribute a collision above
the projectile's free-electron transfer limit. For projectile mass M, electron
mass m and γ = √(1 + (βγ)²), this limit in units with c = 1 is

    Tmax = 2 m (βγ)² / (1 + 2 γ m/M + (m/M)²).

The sampler discards the entire site without redrawing, thinning the Poisson
process. At βγ = 0.21, a 44.8 keV transfer is discarded for a pion and
allowed for a proton. The test fixture checks both rates. The approximation
cannot restore allowed transfers absent from a slower template or model
atomic binding. For βγ ≥ 0.3 the limit exceeds the 50 keV table threshold
for all supported masses.

A uniform fraction along the Geant4 chord sets
the site position and time. The site carries its original transfer energy,
electron multiplicity, offsets and delays together. Its energy is sampled
independently of the Geant4 step deposit. The selection uses HEED transfer
energy while the Geant4 electron threshold uses kinetic energy. That boundary
and step energy correlations still need physics checks.

Training uses the tangent T of the analytic pion helix at each collision.
Write N = (B × T) / |B × T| and V = T × N. For every electron the file
stores signed offsets along T, N and V in cm, plus delay in ns. Runtime
reconstructs the frame with the local chord tangent and field direction.
For η_B below zero, it reverses the V component, reflecting the template
across the plane perpendicular to B. Axial chords use a fixed transverse
axis for the limiting template. `core_cm` counts electrons within 1 mm
of the local tangent. `normal_rms_um` is the RMS of their signed N offsets.

## Binary layout

Version 1 is little endian. The file begins with eight ASCII bytes
`TPCHEED1` and the seven float64 configuration values in [Format.h](Format.h).
In nested order of increasing βγ then increasing |η_B|, each node stores
three float64 values (βγ, |η_B|, path in cm), two uint32 counts (sites,
electrons), a site array and an electron array. Each site stores a float64
energy in eV and two uint32 indices delimiting its half-open electron range
within the node. Each electron stores four float32 components. A uint64
FNV-1a checksum of the preceding bytes ends the file. Loader checks cover
the grid, gas, field, threshold, sizes, offsets, timing, energy, contiguous
indices, checksum and trailing bytes. Use the manifest SHA-256 to identify
the specific calibration before deployment.
