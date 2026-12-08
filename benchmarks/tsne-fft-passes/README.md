# t-SNE interpolation and score experiments

Two independent native prototypes against smallvis `6341627`. Each patch
applies to a separate copy of that revision and uses its existing R API.
The experiments measure different parts of a fit.

## Results

Fusion made every paired fit slower. The spectral score saved 3–4 ms per
warm score on the final rounded grids, with mixed results for a full fit.
Both prototypes reproduced their respective baseline maps exactly on all
70,000 images in both datasets.

| Experiment | Dataset | Baseline median | Prototype median | Median paired time change | Faster pairs | Median peak RSS, baseline → prototype |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Fused, score every 100 | MNIST | 25.57 s | 26.84 s | +1.30 s (+5.1%) | 0/4 | 1,237 → 1,191 MiB |
| Fused, score every 100 | Fashion-MNIST | 24.96 s | 26.25 s | +1.48 s (+5.9%) | 0/4 | 1,214 → 1,189 MiB |
| Spectral, score every 10 | MNIST | 24.03 s | 24.03 s | −0.10 s (−0.4%) | 2/4 | 1,231 → 1,234 MiB |
| Spectral, score every 10 | Fashion-MNIST | 23.93 s | 23.81 s | +0.04 s (+0.2%) | 2/4 | 1,285 → 1,227 MiB |
| Spectral, score every 100 | MNIST | 21.88 s | 22.11 s | +0.23 s (+1.1%) | 1/2 | 1,245 → 1,203 MiB |
| Spectral, score every 100 | Fashion-MNIST | 22.74 s | 22.31 s | −0.43 s (−1.9%) | 2/2 | 1,208 → 1,149 MiB |

Wall times and peak RSS are individual-build medians. Paired changes
and percentages are medians of the within-pair differences and ratios.
Spectral changes at the 10-update interval ranged from −0.97 to +0.22 s on
MNIST and −0.48 to +0.46 s on Fashion-MNIST. Measurements used an Apple M2 on
AC power, four workers, R 4.6.2, Apple Clang at `-O2` and zufft 0.1.0.
[Fusion fits](fused-fits.csv) · [Frequent spectral scoring](spectral-fits.csv) · [Usual spectral scoring](spectral-epoch100-fits.csv)

The fused gradient on the final unrounded grid took 36.97 ms versus 35.41 ms
on MNIST and 38.84 ms versus 37.75 ms on Fashion-MNIST. Holding three real
grids adds two padded arrays and saves a per-point potential array. This
raises the required native workspace by 37.0 and 32.8 MiB respectively.
Whole-process RSS includes the affinity graph and R allocations, and varied
by over 150 MiB across some repetitions of the same build.

The warm spectral score took 23.84 ms versus 27.03 ms on MNIST and 24.56 ms
versus 28.63 ms on Fashion-MNIST with cache hits. It uses an extra packed
spectrum of 18.0 and 16.7 MiB on those final grids. The unrounded score
also improved on both datasets. [Individual batches](field.csv)

At eight frozen checkpoints, on both grid policies, the raw fields, full
normalizers and gradients matched each baseline bit for bit. The spectral
score-only Z differed by at most 3.33 × 10⁻¹² relative. Fusion passed all
129 existing FFT t-SNE expectations. The spectral prototype failed the two
expectations requiring bitwise equality of score-only Z and gradient-call Z.
Both prototype sources passed the scoped clang-tidy checks.
[Fusion accuracy](fused-agreement.csv) · [Spectral accuracy](spectral-agreement.csv)

Keep both implementations as benchmark patches. The next FFT experiment is
to sweep the existing `grid_interval` on the frozen layouts. At intervals
1, 1.25 and 1.5, compare padded area, evaluation time and gradient error
against direct sums, then full-fit time and independent quality scores for
the best candidate. The unrounded final checkpoint grids here contained
2.46 million cells on MNIST and 2.19 million on Fashion-MNIST.

## Implementations

* **Fused interpolation** spreads the unit, x and y charges together into
  three real grids. After the same transforms and convolutions, it gathers
  the three potentials together. It preserves particle order, the nine-node
  interpolation order, and the arithmetic that forms the force. It runs on
  full Parseval gradient calls with source reuse enabled. The score path
  remains the original Parseval evaluation.
* **Spectral scoring** evaluates the existing three-field normalizer on
  score-only calls. It spreads four charges (unit, x, y and squared radius)
  and transforms them forward. For the squared-Cauchy convolution operator
  K, the score identity is
  `Z + N = <u,Ku> + 2<r²,Ku> − 2<x,Kx> − 2<y,Ky>`.
  Here u, x, y and r² denote deposited charge grids using the same centered
  point coordinates. Parseval evaluates the four inner products, with the
  real FFT's half-spectrum multiplicities. This removes three inverse
  transforms and three gathers at the cost of one additional spread and
  forward transform. Gradient calls use the original spatial implementation.

## Reproduce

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

For a smoke check, use the small rectangular layouts. For the recorded
accuracy tables, repeat without `smoke` to include both datasets at updates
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

Small CSV tables accompany this report. Local inputs, per-fit outputs and
plots live in the ignored `cache/` directory.
