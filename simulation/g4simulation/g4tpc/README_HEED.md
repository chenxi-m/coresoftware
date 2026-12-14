# TPC ionization with HEED

This is an opt-in integration for simulation studies. The standard TPC response
remains the default. Select a mode on PHG4TpcSubsystem before generating gas
hits. PHG4TpcElectronDrift reads the saved setting and uses its existing drift,
diffusion, pad-response and truth-association interfaces.

| heed_mode | Ionization input | Geant4 electrons |
| --- | --- | --- |
| 0 | Existing steering, including the optional earlier primary-cluster model | Existing behavior |
| 1 | Restricted spatial HEED templates | Geant4 transports explicit delta electrons. Their gas deposits use the existing energy conversion. |
| 2 | Direct Garfield++ TrackHeed reference | Geant4 still records delta tracks. Drift excludes charge from the ionization electron families that HEED replaces. |

## Build and steer

Use the normal sPHENIX build environment and set MYINSTALL to a private prefix.
The ordinary build includes the table sampler. To include the optional reference
as well, use the following commands from a fresh out-of-source build directory.
Set src to a writable copy of simulation/g4simulation/g4tpc. Autogen creates files there.

~~~bash
"$src/autogen.sh" --prefix="$MYINSTALL" --enable-direct-heed
make -j2
make check
make install
source /opt/sphenix/core/bin/setup_local.sh "$MYINSTALL"
~~~

The reference requires Garfield++, GarfieldRandom and the matching HEED database
in the runtime environment. See the [reference test](tests/README_HEED_DIRECT.md).
For a build without direct HEED, omit the configure flag.

## Select the ionization model

With the accompanying tracking macros, set `G4TPC::HEED_MODE = 1;` before
building the TPC. Select 2 for the optional direct reference. The standard
step limit stays at 1 cm. The hybrid mode limits electron steps to 0.05 mm.
See `detectors/sPHENIX/heed` in the macros repository for a minimal example
and a DST replay test.

In standalone steering, set these parameters on the TPC subsystem before registration.

~~~cpp
tpc->set_int_param("use_primary_cluster_ionization", 0);
tpc->set_int_param("heed_mode", 1);        // 2 for direct HEED
~~~

Use the 75/20/5 Ar/CF4/isobutane mixture at 1 atm with a nonzero field.
The v1 table and direct HEED both use 293.15 K internally. Leave the
Geant4 `TPC_gas_temperature` parameter at its normal default. HEED
does not read that parameter or rescale the electron yield from it.
For hybrid runs, either set `SPHENIX_TPC_HEED_TABLE` in the job environment
or call `drift->set_heed_table_file(path)` before InitRun. Without an override the
[versioned table lookup](heed_table/README.md) uses
$CALIBRATIONROOT/TPC/HEED/v1/tpc_heed_v1.bin. The pilot table has to be
supplied separately. No table is required in direct mode.

The framework opens and checks the file once per drift initialization.
For a shared release, publish the immutable binary and manifest in the site's
calibration distribution. A filesystem such as CVMFS can cache the file on
each worker. For private studies a wrapper may stage a verified copy and point
the environment variable at that path. The reader does no downloading,
copying or cache management. Each process owns the decoded table in memory.

## Gas hits and drift

- Generate fresh G4HIT_TPC for each mode. Keep G4TruthInfo, detector geometry,
  G4GEOPARAM_TPC and FIELD_CONFIG in staged simulations. Keep zero-deposit gas
  steps with a HEED path. A separate compression pass that removes all zero
  deposits can discard ionizing path. Use the same drift seed for replay.
- Version 1 stores the signed projectile PDG in index_i and the gas-step
  length in cm in path_length. The hit_type encodes 0x48450100 + 16 × mode +
  role. Role 0 uses the energy deposit, 1 invokes HEED and 2 identifies a
  replaced direct-mode delta family. Standard hit truth and energy deposits
  stay intact. Mixing old untagged gas hits, laser hits or hits from another
  mode with HEED input is unsupported and triggers an error.
- The stepping action identifies direct-mode ionization electrons from the
  supported projectile step that created them, before the persistent truth
  ID is assigned. It follows Geant4 track IDs through descendants. Electrons
  from external sources and independent conversion products retain the
  ordinary energy response unless they belong to a replaced family.
- Hybrid mode sets a private electron range cut in REGION_TPCGAS. It checks
  the resulting kinetic energy threshold against 50 keV within 1% on the
  first gas step per event. The electron step limit is at most 0.05 mm.
  Geant4 controls secondary production for all particles in this gas region.
  World cuts are unchanged. For the pilot profile the test measured 50.291
  keV in gas and 0.99 keV in the world.
- Both HEED modes use the stored pre-step momentum, chord, path length,
  times and field vector at the midpoint. Each returned electron starts
  at its own position and time. Coordinates are transformed into the TPC
  envelope. The active gas boundary check applies to both HEED sites and
  fallback deposits before computing diffusion. It rejects electrons outside
  the gas or across the membrane, including rounded gas-hit positions beyond
  the end plane. Each electron stays linked to the hit that produced it.
- With drift verbosity set to 1, `TPC_HEED_EVENT` reports gas steps by role,
  collision counts, electrons and endpoints outside the gas. The existing
  `nt_out.root` tuple records electron arrivals. Both modes use a separate
  random stream initialized from `set_seed`.

## Interpretation and limits

The table is a pilot trained with negative pions in a 1.4 T field. Its samples
preserve the joint collision energy, electron count, spatial offsets and
delays. At equal beta gamma it currently shares templates between charged
pions, kaons, protons, antiprotons and muons. Direct mode uses the actual
species. Unsupported particles and beta gamma outside [0.2, 80] use energy
deposits. The table follows the local field direction, uses the last
inclination node beyond absolute eta relative to the field of 1.2, and
uses fixed 1.4 T templates. A 1.2 to 1.6 T input check guards against an
incorrect field scale. This guard does not establish accuracy across that range.

The HEED split is on energy transfer, while Geant4 uses electron kinetic
energy. Atomic binding, energy lost in untracked excitations and independently
sampled projectile energy losses still require validation. Neither HEED mode
conditions collision energies on each Geant4 step's deposited energy.
Geant4 uses the existing fixed gas component densities. Setting the nominal
temperature does not recalculate those densities. The finite gas boxes,
the HEED energy mesh and the limited number of rare high transfers affect
the tails. Endpoint filtering approximates boundary transport.

The pilot verifies injection and reproducibility through electron drift.
It does not validate detector gain, ADC spectra, resolution or production
defaults. Keep source changes and the payload version together when comparing
with the direct reference.
