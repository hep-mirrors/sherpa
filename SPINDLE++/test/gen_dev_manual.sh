#!/bin/bash
# Regenerate spindle_dev_manual.tex from the headers.
#
# The manual's class and method sections are extracted from the declarations
# and the doc comments beside them, so they cannot drift from the code.  The
# introduction, the call graph and the equations section are written by hand
# and live in the .tex between the markers below -- re-running this keeps them.
#
# Usage: bash test/gen_dev_manual.sh   (from the module root or test/)
cd "$(dirname "$0")/.." || exit 2
python3 test/gen_dev_manual.py --write || exit 1
echo "  regenerated the class reference and the coverage table; hand-written parts are untouched."
