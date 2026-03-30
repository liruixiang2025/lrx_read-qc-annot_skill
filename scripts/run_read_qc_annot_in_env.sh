#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SKILL_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

PARAMS_FILE="${SKILL_DIR}/references/read_qc_annot_params.txt"
INPUT_PATH=""
OUTPUT_DIR=""
MARKERS_TSV=""
EXTRA_ARGS=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    --params)
      PARAMS_FILE="$2"
      shift 2
      ;;
    --input)
      INPUT_PATH="$2"
      shift 2
      ;;
    --output)
      OUTPUT_DIR="$2"
      shift 2
      ;;
    --markers)
      MARKERS_TSV="$2"
      shift 2
      ;;
    --)
      shift
      EXTRA_ARGS+=("$@")
      break
      ;;
    *)
      EXTRA_ARGS+=("$1")
      shift
      ;;
  esac
done

if [[ -z "${INPUT_PATH}" || -z "${OUTPUT_DIR}" ]]; then
  echo "[ERROR] Required: --input <path> --output <dir>" >&2
  exit 1
fi

if [[ ! -f "${PARAMS_FILE}" ]]; then
  echo "[ERROR] Params file not found: ${PARAMS_FILE}" >&2
  exit 1
fi

read_kv() {
  local file="$1"
  while IFS= read -r line || [[ -n "$line" ]]; do
    line="$(echo "$line" | sed 's/[[:space:]]*$//')"
    [[ -z "$line" || "$line" =~ ^# ]] && continue
    [[ "$line" != *"="* ]] && continue
    local key="${line%%=*}"
    local val="${line#*=}"
    key="$(echo "$key" | xargs)"
    val="${val%%#*}"
    val="$(echo "$val" | xargs)"
    printf -v "$key" "%s" "$val"
  done < "$file"
}

read_kv "${PARAMS_FILE}"

RUNTIME_ROOT_DEFAULT="${SKILL_DIR}/_runtime"
: "${runtime_mamba_root_prefix:=${RUNTIME_ROOT_DEFAULT}/micromamba-root}"
: "${runtime_conda_pkgs_dirs:=${RUNTIME_ROOT_DEFAULT}/micromamba-pkgs}"
: "${runtime_env_prefix:=${RUNTIME_ROOT_DEFAULT}/skill-envs/read-qc-annot}"
: "${runtime_r_libs_user:=${RUNTIME_ROOT_DEFAULT}/skill-envs/read-qc-annot-rlibs}"

MICROMAMBA_BIN="${RUNTIME_ROOT_DEFAULT}/tools/bin/micromamba"
if [[ ! -x "${MICROMAMBA_BIN}" ]]; then
  MICROMAMBA_BIN="$(command -v micromamba || true)"
fi
if [[ -z "${MICROMAMBA_BIN}" ]]; then
  echo "[ERROR] micromamba not found. Run setup_linux_env.sh first." >&2
  exit 1
fi

export MAMBA_ROOT_PREFIX="${runtime_mamba_root_prefix}"
export CONDA_PKGS_DIRS="${runtime_conda_pkgs_dirs}"
export R_LIBS_USER="${runtime_r_libs_user}"

CMD=(
  "${MICROMAMBA_BIN}" run -p "${runtime_env_prefix}"
  python "${SKILL_DIR}/scripts/run_read_qc_annot.py"
  --input "${INPUT_PATH}"
  --output "${OUTPUT_DIR}"
  --params "${PARAMS_FILE}"
)

if [[ -n "${MARKERS_TSV}" ]]; then
  CMD+=(--markers "${MARKERS_TSV}")
fi
if [[ ${#EXTRA_ARGS[@]} -gt 0 ]]; then
  CMD+=("${EXTRA_ARGS[@]}")
fi

echo "[INFO] Running in env: ${runtime_env_prefix}"
"${CMD[@]}"
