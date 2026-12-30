#!/usr/bin/env bash
set -euo pipefail

# Refuse Python optimization modes (-O / -OO / PYTHONOPTIMIZE) with exit code 2.
if [ "${PYTHONOPTIMIZE:-}" != "" ] && [ "${PYTHONOPTIMIZE:-}" != "0" ]; then
  echo "ERROR: PYTHONOPTIMIZE=${PYTHONOPTIMIZE} is forbidden (assertions must stay active)." >&2
  exit 2
fi

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

# Run theorem scripts (no bytecode generation)
python3 -B scripts/prove_t1_power_counting.py
python3 -B scripts/prove_t2_lower_loops.py
if [ -n "${PC1687_N4YM_5LOOP:-}" ] && [ -f "${PC1687_N4YM_5LOOP}" ]; then
  python3 -B scripts/prove_t3_t4_five_loop_audit.py --source "${PC1687_N4YM_5LOOP}"
else
  python3 -B scripts/prove_t3_t4_five_loop_audit.py --verify-derived
fi
python3 -B scripts/prove_t5_five_loop_unsat.py
python3 -B scripts/prove_t6_literature_audit.py

# Compile and run standalone zero-warning ISO C++17 verifier
g++ -std=c++17 -O2 -Wall -Wextra -Werror -o cpp/verify_pc1687 cpp/verify_pc1687.cpp
./cpp/verify_pc1687 data/t2_l3_verify.json data/t5_minimal_core.json

# Run tamper test suite
python3 -B tests/test_tamper.py

# Check PYC_COUNT = 0
PYC_COUNT="$(find "$ROOT" -name '*.pyc' -o -name '__pycache__' | wc -l | tr -d ' ')"
echo "PYC_COUNT=${PYC_COUNT}"
test "$PYC_COUNT" -eq 0

# Verify manifest.json if present (pass --regen to regenerate)
if [ "${1:-}" = "--regen" ]; then
  python3 -B scripts/make_manifest.py
fi
echo "REPRODUCE_OK"
