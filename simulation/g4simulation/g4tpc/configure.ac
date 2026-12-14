AC_INIT(g4tpc,[1.00])
AC_CONFIG_SRCDIR([configure.ac])
AM_INIT_AUTOMAKE

AC_PROG_CXX(CC g++)
LT_INIT([disable-static])

CXXFLAGS="$CXXFLAGS -Wall -Werror -Wextra -Wshadow"

dnl case $CXX in
dnl  clang++)
dnl    CXXFLAGS="$CXXFLAGS -Wno-c11-extensions -Wno-deprecated-copy"
dnl  ;;
dnl esac

CINTDEFS=" -noIncludePaths  -inlineInputHeader -Wno-inconsistent-missing-override "
AC_SUBST(CINTDEFS)

AC_ARG_ENABLE([direct-heed],
  [AS_HELP_STRING([--enable-direct-heed], [build the optional Garfield++ TrackHeed reference])],
  [], [enable_direct_heed=no])
AS_CASE([$enable_direct_heed], [yes|no], [], [AC_MSG_ERROR([use yes or no for --enable-direct-heed])])
AM_CONDITIONAL([DIRECT_HEED], [test "x$enable_direct_heed" = xyes])

G4_TEST_LIBS=`geant4-config --libs`
AC_SUBST([G4_TEST_LIBS])

AC_CONFIG_FILES([Makefile])
AC_OUTPUT
