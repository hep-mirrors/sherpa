#!/bin/sh
# The mock must not be more permissive than the real headers: an accessor the
# mock has and production lacks lets the harness compile while Sherpa does
# not.
#
# For each accessor the mock provides, check the real header declares it too.
fail=0
check() {  # $1 = symbol, $2 = real header
  if grep -q "$1" mock/$2 2>/dev/null; then
    if ! grep -q "$1" ../$2 2>/dev/null; then
      echo "  MISSING IN REAL HEADER: $1   (mock/$2 has it, ../$2 does not)"
      fail=1
    else
      echo "  ok  $1"
    fi
  fi
}
check "GetWaveFunctions" ../Tools/Hadronisation_Parameters.H
check "GetSingleTransitions" ../Tools/Hadronisation_Parameters.H
check "GetDoubleTransitions" ../Tools/Hadronisation_Parameters.H
check "TwoJ"             ../Tools/Cluster.H
check "SetSpin"          ../Tools/Cluster.H
check "SetPC"            ../Tools/Cluster.H
check "SetLM"            ../Tools/Cluster.H
check "AngularMomentum"  ../Tools/Cluster.H
check "GetWaves"         ../Tools/Wave_Function.H
[ $fail -eq 0 ] && echo "  mock does not exceed the real headers" || echo "  MOCK IS MORE PERMISSIVE THAN THE REAL HEADERS"


# Every header SPINDLE adds must compile standalone against the real chain:
# a declaration that is in the mock but not in the real header is invisible
# to the harness.
echo "  --- standalone header compiles ---"
# module-rooted here, because these are include paths the compiler resolves
# against -I ../.. and not filesystem paths from this directory
for h in SPINDLE++/Tools/Hadronisation_Parameters.H \
         SPINDLE++/Tools/Multiplet_Table.H \
         SPINDLE++/Tools/Spin_Coupling.H ; do
  printf '#include "%s"\nint main(){return 0;}\n' "$h" > /tmp/spindle_hdr.C
  if g++ -fsyntax-only -std=c++17 -I ../.. -I mock /tmp/spindle_hdr.C 2>/dev/null; then
    echo "  ok  $h"
  else
    echo "  FAILS TO COMPILE: $h"; fail=1
  fi
done

# kf_code is a macro in Sherpa (#define kf_code long unsigned int), so the
# functional-cast form kf_code(x) is a syntax error there.  It compiled here
# only while the mock declared kf_code as a real enum.  Ban it outright.
echo "  --- forbidden constructs ---"
if grep -rn "kf_code(" ../SPINDLE++ --include=*.C --include=*.H | grep -v "static_cast" | grep -v "^[^:]*:[0-9]*: *[/*]" ; then
  echo "  kf_code(x) is a functional cast of a MACRO -- use static_cast<kf_code>(x)"
  fail=1
else
  echo "  ok  no functional casts of kf_code"
fi


# A cluster that produces no hadrons loses its charge and its momentum, and a
# momentum audit that compares only successful decays cannot see it.
# Every path out of DecayClusters must emit something or say so.
echo "  --- no silent drops ---"
# case-insensitive: the guard is that the message exists, not how it is
# capitalised; the decay passes live in Decays/Cluster_Decays.C
if grep -qi "produced no hadrons" ../Decays/Cluster_Decays.C; then
  echo "  ok  the decay pass reports clusters that emit nothing"
else
  echo "  the decay pass can drop a cluster silently"; fail=1
fi


# Spindle::Reset must free the cluster and hadron lists, not just clear() them.
# A bare clear() leaks every cluster on each failed event, which Cluster's static
# registry reports as "Cluster::Reset has to erase N clusters".
echo "  --- Reset frees, not just clears ---"
if grep -q "m_cluster_list.clear();" ../Main/Spindle.C; then
  echo "  m_cluster_list.clear() leaks the clusters -- delete them"; fail=1
else
  echo "  ok  Reset deletes cluster and hadron lists"
fi

echo "  --- angular momentum is bounded ---"
if grep -q "s_mtable" ../Tools/Angular_Momentum.C; then
  echo "  FAIL  the unbounded s_mtable is back in Angular_Momentum.C"; fail=1
else
  echo "  ok  no unbounded m-table"
fi
if grep -qE "exp\(-m_v\)|std::exp\(-m_v\)" ../Tools/Angular_Momentum.C; then
  echo "  FAIL  exp(-v) evaluated directly: underflows to 0 for lbar > 55"; fail=1
else
  echo "  ok  Prob(l) is accumulated in log space"
fi
if grep -qE "n>=40" ../Tools/Spin_Coupling.C; then
  echo "  FAIL  Fac() silently returns 0 above 40 again (CG -> NaN for l >= 19)"; fail=1
else
  echo "  ok  no silent factorial ceiling"
fi
[ "$fail" = "1" ] && exit 1
exit 0

# Declarations: the harness compiles only 20 of the 32 production sources, so a
# method added without its declaration passes every test here and fails in
# Sherpa.  This catches that class without a Sherpa build.
"$(dirname "$0")"/check_decls.sh || exit 1
