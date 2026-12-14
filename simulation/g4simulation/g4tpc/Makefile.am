##############################################
# please add new classes/includes/everything else in alphabetical order

AUTOMAKE_OPTIONS = foreign subdir-objects

AM_CXXFLAGS = `geant4-config --cflags`

lib_LTLIBRARIES = \
  libg4tpc.la

AM_CPPFLAGS = \
  -I$(includedir) \
  -isystem$(OFFLINE_MAIN)/include \
  -isystem$(ROOTSYS)/include

AM_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib

libg4tpc_la_LIBADD = \
  -lphfield \
  -lphool \
  -lcdbobjects \
  -lg4detectors \
  -lg4tracking_io \
  -lphg4hit \
  -lphparameter \
  -ltrack \
  -ltrackbase_historic_io \
  -ltpc_io

pkginclude_HEADERS = \
  PHG4TpcCentralMembrane.h \
  TpcClusterBuilder.h \
  PHG4TpcDigitizer.h \
  PHG4TpcDirectLaser.h \
  PHG4TpcDistortion.h \
  PHG4TpcElectronDrift.h \
  PHG4TpcEndCapSubsystem.h \
  PHG4TpcPadBaselineShift.h \
  PHG4TpcPadPlane.h \
  PHG4TpcPadPlaneReadout.h \
  PHG4TpcSubsystem.h

noinst_HEADERS = \
  TpcHeedCuts.h \
  TpcHeedPath.h \
  TpcHeedSource.h \
  TpcHeedTable.h \
  TpcHeedTypes.h \
  heed_table/Format.h \
  TpcPrimaryIonizationModel.h

libg4tpc_la_SOURCES = \
  PHG4TpcCentralMembrane.cc \
  TpcClusterBuilder.cc \
  PHG4TpcDetector.cc \
  PHG4TpcDigitizer.cc \
  PHG4TpcDirectLaser.cc \
  PHG4TpcDisplayAction.cc \
  PHG4TpcDistortion.cc \
  PHG4TpcElectronDrift.cc \
  PHG4TpcEndCapDetector.cc \
  PHG4TpcEndCapDisplayAction.cc \
  PHG4TpcEndCapSteppingAction.cc \
  PHG4TpcEndCapSubsystem.cc \
  PHG4TpcPadBaselineShift.cc \
  PHG4TpcPadPlane.cc \
  PHG4TpcPadPlaneReadout.cc \
  PHG4TpcSteppingAction.cc \
  PHG4TpcSubsystem.cc \
  TpcHeedCuts.cc \
  TpcHeedSource.cc \
  TpcHeedTable.cc \
  TpcPrimaryIonizationModel.cc

if DIRECT_HEED
AM_CPPFLAGS += -DG4TPC_DIRECT_HEED
AM_CXXFLAGS += -pthread
noinst_HEADERS += TpcHeedDirect.h
libg4tpc_la_SOURCES += TpcHeedDirect.cc
libg4tpc_la_LIBADD += -L$(OFFLINE_MAIN)/lib64 -lGarfield -lGarfieldRandom
endif

EXTRA_DIST = \
  README_HEED.md \
  heed_table/README.md \
  heed_table/benchmark.cc \
  heed_table/build.sh \
  heed_table/check_sampling.py \
  heed_table/generate.cc \
  heed_table/manifest.py \
  tests/README_HEED_DIRECT.md

################################################
# linking tests

noinst_PROGRAMS = \
  testexternals

BUILT_SOURCES = testexternals.cc

testexternals_SOURCES = testexternals.cc
testexternals_LDADD = libg4tpc.la

check_PROGRAMS = test_TpcHeedCuts test_TpcHeedPath test_TpcHeedSource test_TpcHeedTable
TESTS = $(check_PROGRAMS)

test_TpcHeedCuts_SOURCES = tests/test_TpcHeedCuts.cc
test_TpcHeedCuts_LDADD = libg4tpc.la $(G4_TEST_LIBS)

test_TpcHeedPath_SOURCES = tests/test_TpcHeedPath.cc

test_TpcHeedSource_SOURCES = tests/test_TpcHeedSource.cc
test_TpcHeedSource_LDADD = libg4tpc.la -lphg4hit -lphparameter_io -lphool -L$(ROOTSYS)/lib -lCore

test_TpcHeedTable_SOURCES = tests/test_TpcHeedTable.cc
test_TpcHeedTable_LDADD = libg4tpc.la

if DIRECT_HEED
check_PROGRAMS += test_TpcHeedDirect
test_TpcHeedDirect_SOURCES = tests/test_TpcHeedDirect.cc
test_TpcHeedDirect_LDADD = libg4tpc.la -L$(OFFLINE_MAIN)/lib64 -lGarfield -lGarfieldRandom
endif

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

clean-local:
	rm -f $(BUILT_SOURCES)
