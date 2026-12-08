# Benchmark fused interpolation and spectral scoring

These are developer benchmarks. Use R with smallvis's dependencies, zufft,
digest, ggplot2 and ragg, plus Python 3 on macOS or Linux for per-process peak
RSS. Prepare the 70,000-image inputs and frozen checkpoints as described in
the [kernel-cache benchmark](../tsne-kernel-cache/README.md). Run commands
from the repository root. Set `R_LIBS` to the library containing zufft.

```sh
stage=$(mktemp -d)
for build in baseline fused spectral
do
  mkdir -p "$stage/$build" "$stage/$build-lib"
  git archive 6341627 smallvis | tar -x -C "$stage/$build"
  if [ "$build" != baseline ]; then
    patch -d "$stage/$build" -p1 < "benchmarks/tsne-fft-passes/$build.patch"
  fi
  R CMD INSTALL -l "$stage/$build-lib" "$stage/$build/smallvis"
done
```

For a smoke check, use the small rectangular layouts. For the full accuracy check, repeat without `smoke` to include both datasets at updates
0, 100, 300 and 1,000 on both grid policies.

```sh
for build in baseline fused spectral
do
  R_LIBS="$stage/$build-lib:$R_LIBS" Rscript --vanilla benchmarks/tsne-fft-passes/check.R "$build" smoke
done

for build in baseline fused spectral
do
  R_LIBS="$stage/$build-lib:$R_LIBS" Rscript --vanilla benchmarks/tsne-fft-passes/check.R "$build"
done
python3 benchmarks/tsne-fft-passes/fit.py "$stage" fused
python3 benchmarks/tsne-fft-passes/fit.py "$stage" spectral
python3 benchmarks/tsne-fft-passes/fit.py "$stage" spectral --epoch 100 --pairs 2
Rscript --vanilla benchmarks/tsne-kernel-cache/plot.R --passes
```

Each dataset uses its saved affinity graph and initialization for four
alternating pairs of 1,000-update fits, with four zufft workers and other
thread pools limited to one. The fusion fits use unrounded Parseval and
score every 100 updates. The spectral fits use cached three-field
normalization and score every 10 updates to exercise score-only calls.
Two additional order-balanced pairs repeat the spectral comparison at the
usual 100-update interval.
Compare builds within each experiment. Fit timing covers affinity
construction, optimization and final scoring. Peak RSS covers the full
fresh R process and is obtained from `wait4`. The plot script first checks
that each candidate's final coordinates exactly match its own baseline.

The following loop measures warm evaluation on the same frozen final layout
for each pair, with both unrounded and rounded grids. Each reported field or
score time averages 16 evaluations after warm-up. The fit and field
benchmarks run sequentially.

```sh
for experiment in fused spectral
do
  for pair in 1 2 3 4
  do
    builds="baseline $experiment"
    if [ $((pair % 2)) = 0 ]; then builds="$experiment baseline"; fi
    for build in $builds
    do
      R_LIBS="$stage/$build-lib:$R_LIBS" Rscript --vanilla benchmarks/tsne-fft-passes/field.R "$build" "$experiment" "$pair"
    done
  done
done
Rscript --vanilla -e 'd <- "benchmarks/tsne-fft-passes"; files <- list.files(file.path(d,"cache"), "-field[.]csv$",full.names=TRUE); write.csv(do.call(rbind,lapply(files,read.csv)), file.path(d,"field.csv"), row.names=FALSE)'
```
