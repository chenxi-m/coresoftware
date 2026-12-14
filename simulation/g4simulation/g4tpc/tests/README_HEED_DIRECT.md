# Direct HEED reference

Build g4tpc with `--enable-direct-heed` for this optional source. The standalone
test also works without the rest of Fun4All. In the g4tpc source directory,
choose a writable scratch directory for `out` and run

```bash
source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.581
test -d "$HEED_DATABASE"
mkdir -p "${out:?set out to a scratch directory}"
g++ -std=c++17 -O2 -pthread -Wall -Wextra -Werror -Wshadow \
    -I. -isystem "$OFFLINE_MAIN/include" -isystem "$ROOTSYS/include" \
    TpcHeedDirect.cc tests/test_TpcHeedDirect.cc \
    -L"$OFFLINE_MAIN/lib64" -lGarfield -lGarfieldRandom $(root-config --libs) \
    -o "$out/test_TpcHeedDirect"
"$out/test_TpcHeedDirect"
```

## Scope

Each call uses the supplied PDG code, exact βγ from 0.2 to 80 and local
magnetic field vector. Supported projectiles are π±, K±, p, antiprotons
and μ±. The gas is Ar/CF₄/isobutane 75/20/5 at 293.15 K and 760 Torr.
HEED transports the delta electrons and reabsorbs photons. The numerical
transfer mesh extends from 2 eV to the smaller of 200 keV and the maximum
kinematically allowed transfer. This source uses no hybrid separation cut.
Adding Geant4 ionization from the same projectile or its delta electrons
would count ionization twice.

Geant4 supplies the gas path length and chord. The sampler divides a step
into pieces for which the expected magnetic deflection is at most 0.05 rad.
It projects each HEED collision back onto the chord, translates its entire
electron cloud and adds each electron's delay to the interpolated collision
time. A homogeneous gas box extends 200 cm from the step midpoint on each
axis. Field gradients and material boundaries during the cascade are
approximations. The caller filters electron endpoints against the TPC volume.

Garfield++ stores its random engine per thread. A synchronous private worker
keeps HEED from replacing the engine used on the calling thread. Each step
consumes one 64-bit seed from the caller's generator. The regression checks
reproducibility, the calling thread's generator, translations, field response,
timing and spatial offsets, supported species and invalid input.

## CPU timing

On ana.581 a single run of the standalone test yielded 35.38 collisions/cm
and 100.82 electrons/cm from 20,000 half-centimeter steps of 1 GeV/c π⁻
in 1.4 T. After initialization these steps took about 0.16 CPU ms each
at fixed βγ. In a separate loop of 100 steps with βγ decreasing by 0.00001
per step, the time rose to about 24 CPU ms per step. Changing βγ causes
HEED to refresh cross sections. The direct reference preserves this update.
The estimates measure the source and test loops, excluding drift, readout,
reconstruction and full-event overhead.
