#!/usr/bin/env bash
# Regenerates every log and the figure.  A failure in any script stops the run:
# pipefail makes the exit status of "python ... | tee" that of python.
# Pass --full to include the largest cutoffs (K = 2048 in check_closability, K = 512 in check_singular).
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs
for f in check_kernels check_gaussian check_weyl check_expdomain check_closability check_singular \
         check_counting check_angular check_combined check_fock check_sensitivity; do
  python3 "$f.py" "$@" 2>&1 | tee "logs/$f.txt"
done
python3 check_revision.py 2>&1 | tee logs/check_revision.txt
python3 make_figure.py 2>&1 | tee logs/make_figure.txt
python3 test_all.py 2>&1 | tee logs/test_all.txt
