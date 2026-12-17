#!/bin/bash
#
# Do the settings, the code and the notes agree?
#
# Three checks, all cheap:
#
#   1. every key read through hadpars->Switch/Option/Get is Registered.  This is not tidiness.  Switch(), Option() and Get() return a
#      typed zero on an unregistered key -- deliberately, so a miss is a bug
#      report rather than a silent default -- so an unregistered key is
#      permanently off in Sherpa and cannot be set from a yaml, while in the
#      harness it works, because the mock's parameter map creates on write.
#
#   2. every registered key is read somewhere.  A registered key nothing reads
#      is a setting a user can put in a yaml to no effect.
#
#   3. every file named in a \where{} in the notes exists, and every method
#      named there exists in that file or its header.  The notes are the only
#      map from the physics to the source; a \where that points at a deleted
#      file is worse than none.
#
# --list  print the full inventory and exit 0.

set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE/../.." || exit 2
fail=0

# registered one at a time, Reg...("key", or as a table row {"key","TAG",
reg=$(grep -oE '(Reg(Switch|Option|Param|Choice)\("[a-z_0-9]+"|\{"[a-z_0-9]+","[A-Z_0-9]+")' \
        SPINDLE++/Tools/Hadronisation_Parameters.C |
      sed -E 's/^Reg[A-Za-z]+\("([a-z_0-9]+)"/\1/; s/^\{"([a-z_0-9]+)".*/\1/' | sort -u)
read_=$(grep -rhoE '(hadpars->(Get|Switch|Option)|\b(On|Opt|Par))\("[a-z_0-9]+"' \
        SPINDLE++/ | sed 's/.*("\(.*\)"/\1/' | sort -u)

# A key built at run time appears in the source as a prefix ending in '_'.
# Such a prefix is taken as reading every registered key that starts with it,
# or the check would report the prefix as unregistered and its real keys as
# unread.
for k in $read_; do
  case "$k" in
    *_) read_=$(printf '%s\n%s\n' "$read_" "$(echo "$reg" | grep "^$k")" \
                | grep -v "^$k\$" | sort -u) ;;
  esac
done
# A Position_Smearing reads three keys named after the context string it is
# constructed with: <ctx>_smearing, <ctx>_smearing_scale, <ctx>_smearing_mode.
# The context is a literal at the construction, so find those and count the
# three keys of each as read.
for c in $(grep -rhoE 'm_smearing\("[a-z_]+"\)' --include='*.C' --include='*.H' \
             SPINDLE++/Tools SPINDLE++/Formation SPINDLE++/Decays SPINDLE++/Main \
             | sed 's/.*("\(.*\)")/\1/' | sort -u); do
  read_=$(printf '%s\n%s\n%s\n%s\n' "$read_" "${c}_smearing" \
          "${c}_smearing_scale" "${c}_smearing_mode" | sort -u)
done
orphan=$(comm -23 <(echo "$read_") <(echo "$reg"))
unused=$(comm -13 <(echo "$read_") <(echo "$reg"))

if [ -n "$orphan" ]; then
  echo "  settings: READ BUT NOT REGISTERED -- dead in production, unsettable from a yaml"
  echo "$orphan" | sed 's/^/      /'
  fail=1
else
  echo "  every key read is registered                               ok"
fi
if [ -n "$unused" ]; then
  echo "  settings: REGISTERED BUT NEVER READ -- a yaml entry that does nothing"
  echo "$unused" | sed 's/^/      /'
  fail=1
else
  echo "  every key registered is read                               ok"
fi

if python3 "$HERE/gen_param_table.py" --check; then
  echo "  the generated parameter table is up to date                ok"
else
  echo "  the appendix parameter table is STALE                      FAILED"
  echo "      run: python3 test/gen_param_table.py --write"
  fail=1
fi

# The mock mirrors production's registered defaults by hand.  It must, because
# the typed accessors carry no fallback: an unset key reads 0, so an empty mock
# does not run "the code's own defaults", it runs zeros.  A hand-kept mirror of
# 70 values can drift, so it is checked rather than trusted.  Not generated: the mirror legitimately carries keys production does
# not register, and a generator silently drops them.
python3 - <<'MOCKPY'
import re, sys
mock = open('SPINDLE++/test/mock/SPINDLE++/Tools/Hadronisation_Parameters.H').read()
have = {m.group(1): m.group(2).strip().rstrip('.')
        for m in re.finditer(r'm_p\["([a-z_0-9]+)"\]\s*=\s*([^;]+);', mock)}
reg = {}
for m in re.finditer(r'Reg(Switch|Option|Param)\("([a-z_0-9]+)","[A-Z_0-9]+",([^)]*)\)',
                     open('SPINDLE++/Tools/Hadronisation_Parameters.C').read()):
    d = m.group(3).strip()
    reg[m.group(2)] = ('1' if d == 'true' else '-1') if m.group(1) == 'Switch' else d.rstrip('.')
# a choice option is registered at 0, its default by construction
for m in re.finditer(r'RegChoice\("([a-z_0-9]+)",',
                     open('SPINDLE++/Tools/Hadronisation_Parameters.C').read()):
    reg[m.group(1)] = '0'
miss = sorted(k for k in reg if k not in have)
bad  = sorted((k, have[k], reg[k]) for k in reg
              if k in have and have[k] != reg[k]
              and not (have[k].startswith('-') and reg[k] == '-1'))
if miss:
    print("  mock parameter mirror is MISSING keys production registers:")
    for k in miss: print("      " + k)
if bad:
    print("  mock parameter mirror DISAGREES with production:")
    for k, h, r in bad: print(f"      {k:<32} mock {h:<10} prod {r}")
if not miss and not bad:
    print("  mock mirrors production's registered defaults            ok")
sys.exit(1 if (miss or bad) else 0)
MOCKPY
[ $? -ne 0 ] && fail=1

python3 - "$@" <<'PY'
import re, os, sys
bad = 0
for tex in ('SPINDLE++/spindle_algorithms.tex','SPINDLE++/cluster_oam.tex',
            'SPINDLE++/spindle_spacetime.tex'):
    if not os.path.exists(tex):
        print(f"  {tex} not found"); bad += 1; continue
    ents = re.findall(r'\\where\{([^}]*)\}\{([^}]*)\}', open(tex).read())
    for path, meths in ents:
        p = path.replace('\\_','_')
        if not os.path.exists(p):
            print(f"  {tex}: \\where points at a file that does not exist: {p}")
            bad += 1
            continue
        #! a .C with its header, or a header with its .C if there is one
        s = open(p).read()
        other = p[:-2] + ('.H' if p.endswith('.C') else '.C')
        s += open(other).read() if os.path.exists(other) else ''
        for m in (x.strip().replace('\\_','_') for x in meths.split(',')):
            name = m.replace('()','')
            if not name or name.startswith(('m_','p_')): continue
            if not re.search(r'\b'+re.escape(name)+r'\s*\(', s):
                print(f"  {tex}: \\where{{{p}}} names {name}, which is not there")
                bad += 1
print("  every \\where in the notes resolves                          "
      + ("ok" if bad==0 else "FAILED"))
sys.exit(1 if bad else 0)
PY
[ $? -ne 0 ] && fail=1
[ "${1:-}" = "--list" ] && exit 0
#
# Keys whose name is built at runtime.
#
# The checks above scan for accessor calls with a literal string argument --
# Get, On, Opt, Par -- and that scan walks this directory too, so writing one
# of those calls out in a comment here would register a setting named after
# its placeholder; say it in words instead.  A key assembled from a prefix
# and a tag is invisible to those checks.  It cannot be verified here,
# because the tag list is in the C++, so such reads are listed: a read whose
# name is concatenated must declare its own keys through Settings with
# SetDefault, as Constituents does.  Get returns 0 for an unregistered key,
# so an undeclared family reads as all zeros.
dyn=$(grep -rn 'Get(std::string(\|On(std::string(\|Opt(std::string(\|Par(std::string(' \
        --include='*.C' --include='*.H' SPINDLE++ 2>/dev/null \
        | grep -v '/test/' || true)
if [ -n "$dyn" ]; then
  echo "  settings: keys built at runtime -- NOT checkable here"
  echo "$dyn" | sed 's/^/      /'
  echo "      each of these must declare its keys itself (Settings +"
  echo "      SetDefault); hadpars->Get on an unregistered key returns 0."
else
  printf '  %-58s %s\n' "no settings key is built at runtime" "ok"
fi

exit $fail
