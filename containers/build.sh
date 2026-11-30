#!/bin/bash
# Build the pipeline image next to this script.
# Usage: containers/build.sh [apptainer|singularity] [extra build options, e.g. --force]
# Without root, needs --fakeroot (subuid/subgid entries for your user).
set -euo pipefail
cd "$(dirname "$0")"
TOOL=${1:-apptainer}
shift || true
"$TOOL" build --fakeroot "$@" mnaseq-sc-nf.sif mnaseq-sc-nf.def
