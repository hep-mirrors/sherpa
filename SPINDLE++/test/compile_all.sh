#!/bin/sh
# Syntax-checks every production source against the real SPINDLE++ headers,
# with only ATOOLS and PHASIC taken from the mock.  Spindle.C and Git_Info.C
# use parts of the Sherpa interface the mock does not model.
set -u
cd "$(dirname "$0")/.." || exit 2
CXX=${CXX:-g++}
INC=$(mktemp -d)
ln -s "$PWD/test/mock/ATOOLS" "$INC/ATOOLS"
ln -s "$PWD/test/mock/PHASIC++" "$INC/PHASIC++"
fail=0; n=0
for f in Tools/*.C Formation/*.C Decays/*.C; do
  case $f in */Git_Info.C) continue;; esac
  n=$((n+1))
  if ! out=$("$CXX" -fsyntax-only -w -std=c++17 -I"$INC" -I.. "$f" 2>&1); then
    fail=$((fail+1)); echo "  FAILS: $f"; echo "$out" | grep error | head -3
  fi
done
rm -rf "$INC"
echo "  compile_all.sh: $((n-fail)) of $n sources compile"
[ $fail -eq 0 ]
