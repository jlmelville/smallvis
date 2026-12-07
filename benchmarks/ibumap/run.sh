#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
cache=${IBUMAP_CACHE:-"$here/cache"}
mkdir -p "$cache"
cache=$(cd "$cache" && pwd)
up="$cache/upstream"
for opt in "$@"; do
  case "$opt" in
    --event|--zufft) ;;
    *) echo "Usage: $0 [--event] [--zufft]" >&2; exit 2 ;;
  esac
done
if [[ ! -d "$up/.git" ]]; then
  git clone --branch v0.1.0 --depth=1 https://github.com/Bachery/ibUMAP.git "$up"
fi
[[ $(git -C "$up" rev-parse HEAD) == 8bbb73bbf50c3ac3bfa2146c1309c116a8dc45c5 ]] ||
  { echo "Expected the pinned v0.1.0 checkout in $up" >&2; exit 1; }
python="$cache/venv/bin/python"
if [[ ! -x "$python" ]]; then uv venv --python 3.11.14 "$cache/venv"; fi
uv pip install --quiet --python "$python" -r "$here/requirements.txt" "$up"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 IBUMAP_FFT_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MPLBACKEND=Agg
cd "$up"
if [[ ! -f datasets/processed/mnist784/metadata.json ]]; then
  "$python" scripts/datasets/image_benchmarks/download.py mnist784
  "$python" scripts/datasets/image_benchmarks/prepare.py mnist784
fi
"$python" experiments/mechanism/scripts/01_prepare_fixed_inputs.py \
  --suite 50k_100k --dataset mnist784 --threads 1 --run
# Build the current source in the cache so prior debug objects cannot affect timings.
mkdir -p "$cache/rlib"
cd "$cache"
R CMD build --no-build-vignettes --no-manual "$root/smallvis"
version=$(Rscript --vanilla -e 'cat(read.dcf(commandArgs(TRUE)[1], "Version"))' "$root/smallvis/DESCRIPTION")
R CMD INSTALL -l "$cache/rlib" "smallvis_${version}.tar.gz"
"$python" "$here/experiment.py" "$cache" "$@"
