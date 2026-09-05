#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
REPO_ROOT="$(cd "${ROOT_DIR}/../.." && pwd)"
PYTHON_BIN="${PYTHON_BIN:-${REPO_ROOT}/.venv/bin/python}"
if [[ ! -x "${PYTHON_BIN}" ]]; then PYTHON_BIN="$(command -v python3)"; fi

# Switching rates straddling the critical value alpha_c ~ 1.554. The dense set
# is used for the tau(Delta) family and the order-parameter figure; the three
# bold ones are the sub / critical / super representatives.
ALPHAS=(1.24521 1.35000 1.45000 1.52000 1.55652 1.62000 1.70000 1.78000 1.86782)
ALPHAS_TRAJ=(1.24521 1.55652 1.86782)

CXX_FLAGS="-std=c++17 -O3 -march=native -pipe -pthread"

echo ">> compiling"
g++ ${CXX_FLAGS} -o "${ROOT_DIR}/simulate_trajectories"       "${SCRIPT_DIR}/simulate_trajectories.cpp"
g++ ${CXX_FLAGS} -o "${ROOT_DIR}/simulate_extinction_scaling" "${SCRIPT_DIR}/simulate_extinction_scaling.cpp"

echo ">> example log y(t) trajectories"
for a in "${ALPHAS_TRAJ[@]}"; do "${ROOT_DIR}/simulate_trajectories" "$a"; done

echo ">> extinction-time vs barrier-height scaling (17 barrier depths per alpha, single pass)"
for a in "${ALPHAS[@]}"; do "${ROOT_DIR}/simulate_extinction_scaling" "$a" 12000 20000; done

echo ">> invasion exponent lambda(alpha) on a fine grid"
"${PYTHON_BIN}" "${SCRIPT_DIR}/compute_lambda_of_alpha.py"

echo ">> plotting"
"${PYTHON_BIN}" "${SCRIPT_DIR}/plot_trajectories.py"
"${PYTHON_BIN}" "${SCRIPT_DIR}/plot_extinction_scaling.py"
"${PYTHON_BIN}" "${SCRIPT_DIR}/plot_critical_point.py"

echo ">> done. Figures in ${ROOT_DIR}/plots/{trajectories,extinction_scaling,critical_point}"
