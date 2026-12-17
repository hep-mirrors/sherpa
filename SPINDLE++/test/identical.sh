#!/bin/bash
#
# Identical-output guard for the formation and decay chain.
#
#   ./identical.sh --record    write the reference digests
#   ./identical.sh             compare against them
#
# Every draw comes off one random stream, so a change that only reorders the
# draws shows up here even when the distribution is untouched.  That makes it
# the check for a pure refactor: it must not move a single number.
#
# It runs hadron_cluster_test, and lep_test at the defaults and with the
# two-step z of the decays into a hadron and a cluster (decay_z 1 and 2);
# lep_test takes
# its settings from SET=key=value,..., and NEV sets the number of events.
#
# Numbers are filtered out of pointer-valued and timing lines, which legitimately
# differ between builds.  Nothing else is filtered: if a count moves, it moves.

set -u
cd "$(dirname "$0")" || exit 2
REF=.identical_ref
NEV=${NEV:-100}

canon() {                 # strip what a rebuild may legitimately change
  sed -e 's/0x[0-9a-f]\{6,\}/PTR/g' \
      -e 's/[0-9]\+ ms/T ms/g' \
      -e '/^SPINDLE Multiplet_Table:/d'
}

run_all() {
  echo "### hadron_cluster_test"
  ./hadron_cluster_test 2>&1 | canon
  for set in "" "decay_z=1" "decay_z=2"; do
    echo "### lep_test $NEV events, SET=$set"
    SET="$set" ./lep_test "$NEV" 2>&1 | canon
  done
}

#
# --record refuses to overwrite an existing reference.  Replacing one declares
# that the output should have moved, so it needs --force and keeps the old
# reference beside it under .prev.  The reference carries the tree's own
# fingerprint, so a stale one announces itself.
fingerprint() { cat ../*/*.C ../*/*.H mock/SPINDLE++/Tools/*.H \
                    mock/SPINDLE++/Tools/*.cpp 2>/dev/null | md5sum | cut -d" " -f1; }

if [ "${1:-}" = "--record" ] || [ "${1:-}" = "--force" ]; then
  if [ -f "$REF" ] && [ "${1:-}" != "--force" ]; then
    echo "  identical.sh: a reference already exists, recorded against tree"
    echo "                $(head -1 "$REF")"
    echo "  Refusing to overwrite it.  If the output SHOULD move, say so:"
    echo "                ./identical.sh --force"
    exit 2
  fi
  [ -f "$REF" ] && cp "$REF" "$REF.prev"
  { echo "# tree $(fingerprint)  NEV=$NEV  $(date -u +%FT%TZ)"; run_all; } > "$REF"
  echo "  identical.sh: reference recorded ($(wc -l < "$REF") lines, NEV=$NEV)"
  [ -f "$REF.prev" ] && echo "  previous reference kept as $REF.prev"
  exit 0
fi

if [ ! -f "$REF" ]; then
  echo "  identical.sh: no reference.  Run ./identical.sh --record BEFORE the change."
  exit 2
fi

{ echo "# tree $(fingerprint)  NEV=$NEV"; run_all; } > "$REF.new"
# compare the output, not the header: the fingerprint changes on any edit and is
# there to be reported, not to fail the run on its own
if diff -q <(tail -n +2 "$REF") <(tail -n +2 "$REF.new") > /dev/null; then
  echo "  identical.sh: output identical to the reference ok"
  rm -f "$REF.new"
  exit 0
fi
echo "  identical.sh: OUTPUT MOVED -- this is not a pure refactor."
diff "$REF" "$REF.new" | head -40
echo "  (full diff: $REF vs $REF.new)"
exit 1
