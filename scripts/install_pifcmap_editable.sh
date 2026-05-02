#!/usr/bin/env bash
set -euo pipefail

ENV_NAME="${1:-pifcmap}"
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

if [[ ! -f "${REPO_ROOT}/pyproject.toml" || ! -d "${REPO_ROOT}/src/pifcmap" ]]; then
  echo "This script must be run from a valid pIFCmap source checkout." >&2
  exit 2
fi

if ! command -v conda >/dev/null 2>&1; then
  echo "conda is required but was not found in PATH." >&2
  exit 2
fi

if ! conda env list | awk '{print $1}' | grep -qx "${ENV_NAME}"; then
  echo "Conda environment '${ENV_NAME}' was not found." >&2
  echo "Create it first, for example:" >&2
  echo "  mamba env create -n ${ENV_NAME} -f ${REPO_ROOT}/environment.yml" >&2
  exit 2
fi

MPLCONFIGDIR="${MPLCONFIGDIR:-${TMPDIR:-/tmp}/pifcmap_mplconfig_${USER:-user}}"
export MPLCONFIGDIR
mkdir -p "${MPLCONFIGDIR}"

cd "${REPO_ROOT}"
conda run -n "${ENV_NAME}" python -m pip install -e . --no-build-isolation --no-deps
conda run -n "${ENV_NAME}" pifcmap --version
conda run -n "${ENV_NAME}" python -m pip check
conda run -n "${ENV_NAME}" python -c "import pifcmap, mobidb_lite, localcider, sklearn, joblib, matplotlib, Bio; print('pIFCmap editable install OK')"
