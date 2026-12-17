#!/bin/bash
# Header hygiene: the compile errors the mock cannot catch, such as a missing
# <cstdint> that the mock supplies transitively, or ATOOLS::kf_u where kf_u is
# a macro in production and an enumerator in the mock.
#
# Point this at a production ATOOLS tree:
#     ./hygiene.sh /path/to/SHERPA/ATOOLS
# With no argument it runs the checks that need no reference tree.

set -u
#! the module this script lives in; without it no check can run, so fail
SP="$(cd "$(dirname "$0")/.." && pwd)" || { echo "  cannot find the module"; exit 2; }
[ -d "$SP/Tools" ] || { echo "  $SP is not the SPINDLE++ module"; exit 2; }
AT="${1:-}"
fail=0
say() { printf '  %-58s %s\n' "$1" "$2"; }
bad() { say "$1" "FAILED"; fail=1; }

echo "=== SPINDLE header hygiene ==="

# No SPINDLE++/SPINDLE++ inside the module.  Unpacking a tarball over an
# older tree can leave one behind -- tar does not delete what the archive
# omits -- and cmake then fails at install time with "cannot duplicate
# symlink ... because: A directory already exists at that location".
echo "  --- no self-referential path inside the module ---"
if [ -e "$SP/SPINDLE++" ]; then
  echo "  SPINDLE++/SPINDLE++ EXISTS -- delete it: rm -f SPINDLE++/SPINDLE++"
  echo "      It breaks cmake install and is left over from an older tarball."
  fail=1
else
  echo "  ok  no SPINDLE++/SPINDLE++"
fi

# ---------------------------------------------------------------- macros ---
# A production macro can never be namespace-qualified: ATOOLS::kf_u expands to
# "ATOOLS::2".  It can also never be shadowed by a SPINDLE identifier.
if [ -n "$AT" ] && [ -d "$AT" ]; then
  grep -rhoP '^\s*#define\s+\K[A-Za-z_][A-Za-z0-9_]*' "$AT" | sort -u > /tmp/.prodmacros
  # strip comments first: the explanation of this very rule must not trip it
  find "$SP" \( -name '*.C' -o -name '*.H' \) -print0 \
    | xargs -0 sed -e 's://.*::' -e '/\/\*/,/\*\//s:.*::' \
    | grep -oP 'ATOOLS::\K[A-Za-z_][A-Za-z0-9_]*' | sort -u > /tmp/.qualified
  hits=$(comm -12 /tmp/.qualified /tmp/.prodmacros)
  if [ -n "$hits" ]; then
    bad "no ATOOLS::X where X is a production macro"
    echo "$hits" | sed 's/^/      ATOOLS::/'
    for h in $hits; do grep -rn "ATOOLS::$h" "$SP" | sed 's/^/        /'; done
  else
    say "no ATOOLS::X where X is a production macro" "ok"
  fi
else
  say "macro check SKIPPED (pass an ATOOLS path)" "--"
fi

# -------------------------------------------------------------- includes ---
# Every standard name used must have its own include, in the file or -- for a
# .C file -- in its own header.  The mock's headers pull in more than
# production's, so a missing include compiles here and not there.
declare -A NEED=(
  [uint64_t]=cstdint [uint32_t]=cstdint [int64_t]=cstdint
  [std::sqrt]=cmath  [std::pow]=cmath   [std::fabs]=cmath  [std::log]=cmath
  [std::sort]=algorithm [std::max_element]=algorithm
  [std::string]=string [std::vector]=vector [std::map]=map [std::set]=set
  [std::ostringstream]=sstream [std::setw]=iomanip
  [getenv]=cstdlib [atof]=cstdlib [printf]=cstdio
)
miss=0
for f in $(find "$SP" -name '*.C' -o -name '*.H'); do
  body=$(sed 's://.*::' "$f")
  for sym in "${!NEED[@]}"; do
    # \b so that std::setw does not count as a use of std::set
    grep -qE -- "${sym}\\b" <<<"$body" || continue
    grep -q "^#include <${NEED[$sym]}>" "$f" && continue
    own="${f%.C}.H"
    [ "$own" != "$f" ] && [ -f "$own" ] && \
      grep -q "^#include <${NEED[$sym]}>" "$own" && continue
    echo "      ${f#$SP/}: uses $sym, no <${NEED[$sym]}>"
    miss=1
  done
done
[ $miss -eq 0 ] && say "every std symbol has its own include" "ok" \
                || bad "every std symbol has its own include"

# ----------------------------------------------------------- four-vectors ---
# Sherpa spells the Minkowski product a*b.  A private Dot4() means the mock is
# missing operator*.  Only the production sources are searched, so the test
# directory's own mentions do not match.
d4=$(find "$SP" -path "$SP/test" -prune -o \( -name '*.C' -o -name '*.H' \) \
       -print0 | xargs -0 grep -ln "Dot4" 2>/dev/null)
if [ -n "$d4" ]; then
  bad "no private Minkowski helper (use a*b)"
  echo "$d4" | sed 's/^/      /'
else
  say "no private Minkowski helper (use a*b)" "ok"
fi

# The naive Abs2 loses precision for near-lightlike momenta; production uses
# (E+pz)(E-pz)-px^2-py^2 and so must the mock, or the harness runs at a
# different accuracy from the build it is meant to model.
MV="$(dirname "$0")/mock/ATOOLS/Math/Vec4.H"
if [ -f "$MV" ]; then
  grep -q 'm\[0\]+m\[3\]' "$MV" && say "mock Abs2 uses the factorised form" "ok" \
                                || bad "mock Abs2 uses the factorised form"
  for m in 'operator\*(const Vec4' 'Abs()' 'PPerp2()' 'Y()' 'Mass()'; do
    grep -q "$m" "$MV" || bad "mock Vec4 provides $m"
  done
  say "mock Vec4 covers the production methods SPINDLE calls" "ok"
fi

# --------------------------------------------------- mock coverage report ---
# Files the harness never compiles are the ones production errors come from.
#! the Makefile's own list of what it compiles, not a guess from its text
built=$(make -s -C "$(dirname "$0")" print-prod | tr ' ' '\n' | sed 's|^\.\./||' | sort -u)
# editor artefacts are not sources: an emacs autosave (#f.C#) or lock (.#f.C)
# is left out
all=$(cd "$SP" && find . -name '*.C' -not -name '#*' -not -name '.#*' \
        | sed 's|^\./||' | sort)
un=$(comm -13 <(echo "$built") <(echo "$all"))
n=$(echo "$un" | grep -c . )
echo "  --- $n source files the harness does NOT compile ---"
echo "$un" | sed 's/^/      /'

echo
[ $fail -eq 0 ] && echo "  hygiene checks passed" || echo "  SOME HYGIENE CHECKS FAILED"
exit $fail
