#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export CXX="${CXX:-c++}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
python3 check_affine.py
python3 check_layers.py
python3 check_symmetry.py
if [[ -n "${MATHLIB_ROOT:-}" ]]; then here="$(pwd)"; (cd "$MATHLIB_ROOT" && lake env lean "$here/Affine.lean"); else echo "Lean not requested. Set MATHLIB_ROOT to the local mathlib checkout to run the finite lemmas."; fi
echo "REPLAY FINISHED"
