#!/usr/bin/env bash
set -o pipefail

project_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
NVHPC_ROOT="${NVHPC_ROOT:-/opt/nvidia/hpc_sdk/Linux_x86_64/24.1}"
export NVHPC_ROOT
export PATH="$NVHPC_ROOT/compilers/bin:$PATH"
cd "$project_dir"

make all "$@" 2>&1 | tee build.log
