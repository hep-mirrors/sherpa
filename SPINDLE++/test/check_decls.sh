#!/bin/bash
# Every "Class::method" defined in a .C must be declared in the matching .H.
#
# This exists because twelve production sources -- listed by --list -- are
# compiled by no test target: the mock shadows their headers, or nothing in the
# harness pulls them in.  A method added to one of those .C files without its
# declaration builds fine here and fails in Sherpa, which is exactly what
# happened to Double_Transitions::RawWeight.  This is the cheap half of a
# compile: it will not catch a type error, but it catches the whole class of
# "no declaration matches".
cd "$(dirname "$0")/../.." || exit 1
fail=0
for c in SPINDLE++/*/*.C; do
  h="${c%.C}.H"
  [ -f "$h" ] || continue
  cls=$(basename "${c%.C}")
  grep -oE "^[A-Za-z_:<>,\* &]+[ \*&]${cls}::[A-Za-z_][A-Za-z_0-9]*" "$c" 2>/dev/null |
    sed "s/.*${cls}:://" | sort -u | while read -r m; do
      [ -z "$m" ] && continue
      [ "$m" = "$cls" ] && continue          # constructor
      if ! grep -q "\b$m\b" "$h"; then
        echo "  NOT DECLARED: $cls::$m   ($h)"
        echo x >> /tmp/.decl_fail
      fi
    done
done
if [ "$1" = "--list" ]; then
  echo "  --- production sources no test target compiles ---"
  ls SPINDLE++/*/*.C | xargs -n1 basename | sort > /tmp/.a
  grep -ohE "\.\./SPINDLE\+\+/[A-Za-z]+/[A-Za-z_0-9]+\.C" test/Makefile |
    xargs -n1 basename | sort -u > /tmp/.b
  comm -23 /tmp/.a /tmp/.b | sed 's/^/  /'
fi
if [ -s /tmp/.decl_fail ]; then rm -f /tmp/.decl_fail; exit 1; fi
echo "  ok  every definition has a declaration"

#
# Every source is in its CMakeLists.txt.
#
# The harness has its own Makefile, so a new .C file compiles and passes every
# guard here while never entering the Sherpa build at all.  It then fails at
# link time in Sherpa, with an undefined reference rather than a compile error,
# which points at the caller instead of at the missing file.
#
miss=0
for f in SPINDLE++/*/*.C; do
  d=$(dirname "$f")
  cm="$d/CMakeLists.txt"
  [ -f "$cm" ] || continue
  b=$(basename "$f")
  grep -q -- "$b" "$cm" && continue
  echo "  NOT IN THE SHERPA BUILD: $f   ($cm)"
  miss=1
done
if [ $miss -ne 0 ]; then exit 1; fi
echo "  ok  every source is in its CMakeLists.txt"
#
# And every header is in its CMakeLists.txt too.  A source missing from the
# list gives an undefined reference at link time; a missing header is not
# installed.
#
# A missing header does not break the build, which is exactly why it survives:
# it breaks `make install`, so the header is absent from the installed tree and
# anything outside the package that includes it fails, far from here and long
# afterwards.  Cheap to check, invisible otherwise.
hmiss=0
for d in SPINDLE++/*/; do
  cm="$d/CMakeLists.txt"; [ -f "$cm" ] || continue
  for h in "$d"*.H; do
    [ -e "$h" ] || continue
    b=$(basename "$h")
    grep -q "$b" "$cm" || { echo "  header not in CMakeLists: $h"; hmiss=1; }
  done
done
# exit 1, as the checks above do -- `fail` is set nowhere else in this script
# and read nowhere at all, so setting it would have reported success while
# printing the failure, which is the one thing a guard must never do.
if [ $hmiss -ne 0 ]; then exit 1; fi
echo "  ok  every header is in its CMakeLists.txt"


#
# Every Ana("name") has a histogram registered for it.
#
# Spindle_Analysis::Fill refuses a name it does not know -- correctly, so a typo
# cannot invent an empty histogram that reads as a measurement of zero.  This
# checks the other direction: a histogram filled but never registered has
# every Insert rejected and its .dat file never appears.
#
# Literal names only.  Names built at runtime (string + tag) cannot be checked
# here and are listed as unverifiable rather than passed over in silence.
miss=0; dyn=0
# a trailing underscore means the name is concatenated at runtime -- skip those
# Scoped to the sources, test/ excluded, so names in comments here are not
# collected as histogram names.
for n in $(find SPINDLE++ -path 'SPINDLE++/test' -prune -o \
             \( -name '*.C' -o -name '*.H' \) -print0 \
             | xargs -0 grep -ho 'Ana("[A-Za-z0-9_]*")' 2>/dev/null \
             | sed 's/Ana("//;s/")//' | grep -v '_$' | sort -u); do
  grep -q "m_histos\[\"$n\"\]" SPINDLE++/Tools/Spindle_Analysis.C && continue
  echo "  Ana(\"$n\") has no histogram registered in Spindle_Analysis::Init"
  miss=1
done
dyn=$(grep -rc 'Ana(std::string\|Ana(n)\|Ana(t+' SPINDLE++ 2>/dev/null | grep -v ':0' | wc -l)
if [ $miss -ne 0 ]; then exit 1; fi
#
# There is no "declared but never defined" check: grep on the sources cannot
# do it accurately, because a class is routinely split over several files
# and inline
# definitions, pure virtuals and defaulted methods each need an exception.
# The right tool is nm on the built objects.
#
echo "  ok  every literal Ana() name is registered ($dyn files build names at runtime, unverifiable here)"

# every CMakeLists.txt: balanced parentheses, every source and header in the
# directory listed, nothing listed that does not exist
python3 - <<'PYEOF' || fail=1
import re,glob,os,sys
bad=0
for d in ['Main','Tools','Formation','Decays']:
    f=os.path.join('SPINDLE++',d,'CMakeLists.txt')
    s=open(f).read()
    listed=set(re.findall(r'\b(\w+\.[CH])\b',s))-{'Git_Info.C'}
    have=set(os.path.basename(x) for x in glob.glob(os.path.join('SPINDLE++',d,'*.[CH]')))-{'Git_Info.C'}
    probs=[]
    if s.count('(')!=s.count(')'): probs.append("unbalanced parentheses")
    if have-listed: probs.append("not listed: "+' '.join(sorted(have-listed)))
    if listed-have: probs.append("listed, absent: "+' '.join(sorted(listed-have)))
    if probs: bad=1; print("  FAILS  %s/CMakeLists.txt: %s" % (d,'; '.join(probs)))
if not bad: print("  ok  every CMakeLists.txt is balanced and lists exactly its files")
sys.exit(bad)
PYEOF
# the manual's class reference and coverage table, against the headers
( cd SPINDLE++ && python3 test/gen_dev_manual.py ) || fail=1

exit ${fail:-0}
