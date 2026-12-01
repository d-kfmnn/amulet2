#!/bin/sh
die () {
  echo "*** configure.sh: $*" 1>&2
  exit 1
}
usage () {
cat <<EOF
usage: configure.sh [ <option> ... ]

where <option> is one of the following

  -h      print this command line option summary
  -g      compile with debugging support
  -c      compile with assertion checking (default with '-g')

  --cadical=DIR        use the CaDiCaL build in DIR (needs DIR/src/cadical.hpp
                       and DIR/build/libcadical.a), of any version.

If neither '--cadical=DIR' nor '\$CADICAL' is given, a build of CaDiCaL
$CADICAL_VERSION is looked for in '../cadical'.

and for debugging and testing you can also use

  --test-only          do not compile checker but only unit test
  --verbose-parsing    print scanned tokens and parsed polynomials
EOF
}
# the CaDiCaL release AMulet is built and tested with; certificates written
# with '-substitute -lean-reflect' carry CaDiCaL's LRAT proof, which differs
# between releases
CADICAL_VERSION=3.0.1

debug=no
check=undefined
cadical="$CADICAL"
test
while [ $# -gt 0 ]
do
  case "$1" in
    -h|--help) usage; exit 0;;
    -c) check=yes;;
    -g) debug=yes;;
    --cadical=*) cadical=`echo "$1" | sed -e 's,^--cadical=,,'`;;
    --cadical) shift; [ $# -gt 0 ] || die "argument to '--cadical' missing"
               cadical="$1";;
    -*) die "invalid option '$1' (try '-h')";;
  esac
  shift
done
if [ $debug = yes ]
then
  check=yes
elif [ $check = undefined ]
then
  check=no
fi
CFLAGS="-Wall -Wextra -std=c++11"
if [ $debug = yes ]
then
  CFLAGS="$CFLAGS -g3"
else
  CFLAGS="$CFLAGS -O3"
fi
[ $check = no ] && CFLAGS="$CFLAGS -DNDEBUG"
[ "$CC" = "" ] && CC=g++


if [ -d /tmp/ ]
then
  tmp=/tmp/amulet-configure-$$
  trap "rm -f $tmp*" 2
cat >$tmp.c <<EOF
#include <stdio.h>
#include <stdlib.h>
#include <sys/time.h>
#include <sys/resource.h>
int main () {
  struct rusage u;
  if (getrusage (RUSAGE_SELF, &u)) return 0;
  double t = u.ru_utime.tv_sec + 1e-6 * u.ru_utime.tv_usec;
  t += u.ru_stime.tv_sec + 1e-6 * u.ru_stime.tv_usec;
  size_t s = ((size_t) u.ru_maxrss) << 10;
  printf ("%f seconds\n%zu bytes\n", t, s);
  return 42;
}
EOF
  if $CC $CFLAGS $tmp.c -o $tmp.exe 1>/dev/null 2>/dev/null
  then
    $tmp.exe 1>/dev/null 2>/dev/null
    [ $? = 42 ] && CFLAGS="$CFLAGS -DHAVEGETRUSAGE"
  fi
  rm -f $tmp*
cat >$tmp.c <<EOF
#include <stdio.h>
int main () {
  FILE * file = fopen ("configure.sh", "r");
  if (!file) return 1;
  int ch = getc_unlocked (file);
  fclose (file);
  return ch == '#' ? 42 : 1;
}
EOF
  if $CC $CFLAGS $tmp.c -o $tmp.exe 1>/dev/null 2>/dev/null
  then
    $tmp.exe 1>/dev/null 2>/dev/null
    [ $? = 42 ] && CFLAGS="$CFLAGS -DHAVEUNLOCKEDIO"
  fi
  rm -f $tmp*
fi
AIGLIB="../aiger/aiger.o"

# locate the CaDiCaL build used for the integrated equivalence check
is_cadical_build () {
  [ -f "$1/src/cadical.hpp" ] && [ -f "$1/build/libcadical.a" ]
}
cadical_version () {
  if [ -f "$1/VERSION" ]; then cat "$1/VERSION"; else echo unknown; fi
}
found=""
if [ x"$cadical" != x ]
then
  # given explicitly: used whatever its version
  is_cadical_build "$cadical" || \
    die "no CaDiCaL build in '$cadical' (needs src/cadical.hpp and build/libcadical.a)"
  found="$cadical"
  version=`cadical_version "$found"`
  [ "$version" = "$CADICAL_VERSION" ] || \
    echo "warning: using CaDiCaL $version, AMulet is tested with $CADICAL_VERSION"
else
  dir=../cadical
  if is_cadical_build $dir
  then
    version=`cadical_version $dir`
    if [ "$version" = "$CADICAL_VERSION" ]
    then
      found=$dir
    else
      echo "skipping CaDiCaL $version in '$dir' (need $CADICAL_VERSION)"
    fi
  fi
  if [ x"$found" = x ]
  then
    cat 1>&2 <<EOF
*** configure.sh: could not find a build of CaDiCaL $CADICAL_VERSION
CaDiCaL is not shipped with AMulet. Build it next to AMulet with

  git clone --branch rel-$CADICAL_VERSION https://github.com/arminbiere/cadical.git ../cadical
  (cd ../cadical && ./configure && make)

or use '--cadical=DIR' for an existing build (of any version).
EOF
    exit 1
  fi
fi
case "$found" in
  /*) ;;
  *) found=`cd "$found" && pwd`;;
esac
CADICAL_INC="-I$found/src"
CADICAL_LIB="$found/build/libcadical.a"
echo "using CaDiCaL `cadical_version "$found"` in '$found'"

echo "$CC $CFLAGS"
rm -f makefile

BUILD=build/
if [ -d "$BUILD" ]
then
  echo "reusing existing build directory '$BUILD'"
else
  mkdir "$BUILD" || exit 1
  echo "new build directory '$BUILD'"
fi


sed \
  -e "s,@CC@,$CC," \
  -e "s,@CFLAGS@,$CFLAGS," \
  -e "s,@AIGLIB@,$AIGLIB," \
  -e "s,@CADICAL_INC@,$CADICAL_INC," \
  -e "s,@CADICAL_LIB@,$CADICAL_LIB," \
makefile.in > makefile
