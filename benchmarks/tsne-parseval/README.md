# Parseval normalization for zufft t-SNE

Parseval reduced full-fit wall time in all eight pairs. On these 70,000-image
workloads it saved about three seconds per 1,000-update fit on MNIST and two
and a half seconds on Fashion-MNIST.

| Dataset | Gather median | Parseval median | Median paired saving | Range of paired savings | Final KL, gather → Parseval |
| --- | ---: | ---: | ---: | ---: | ---: |
| MNIST | 28.94 s | 26.17 s | 3.05 s (10.4%) | 2.51–3.53 s | 2.95861 → 2.95703 |
| Fashion-MNIST | 27.75 s | 25.20 s | 2.55 s (9.2%) | 2.33–2.87 s | 2.80486 → 2.80670 |

Times are medians across four runs per variant. Savings and percentages are
calculated within each pair before taking their medians. [Individual fits](timings.csv)

| Largest difference on four frozen layouts | Relative Z | Relative gradient | Absolute gradient component |
| --- | ---: | ---: | ---: |
| MNIST | 9.13e-15 | 9.97e-14 | 6.86e-20 |
| Fashion-MNIST | 1.28e-14 | 1.61e-13 | 1.08e-19 |

Raw repulsive forces were bit-identical at all eight checkpoints. At the
final Fashion-MNIST checkpoint the gradient error was 1.28e-14 relative to
the repulsive term alone. Each independent full fit reproduced its own final
KL across all four runs. [Per-checkpoint agreement](agreement.csv)

## Normalization

With the same interpolation weights for spreading and gathering, summing the
gathered Cauchy potential is equivalent to taking the inner product of the
deposited unit charges with their convolved grid. The candidate computes that
scalar from the real kernel spectrum and squared charge spectrum, divides by
the padded grid area and subtracts the point count. Interior packed frequencies
count twice. The zero column and an even-length Nyquist column count once.
This saves one inverse 2D FFT and one nine-node gather per point on each
gradient or score evaluation. The three force fields still use the squared
Cauchy kernel.

## Experiment

Both datasets use all 70,000 images, the first 45 non-self exact Euclidean
pixel neighbors and perplexity 15. Distances are in units of pixel intensity
divided by 255. The initial coordinates project every image onto the first two
PCs learned from a fixed 5,000-image sample and scale PC1 to SD 0.0001.
Each build receives identical saved inputs. Every timed fit verifies the hash
of the symmetric affinity matrix against the trajectory run.

A separate gather fit saved coordinates at updates 0, 100, 300 and 1,000.
Both installed builds evaluated exactly those coordinates and affinities.
The initial gradient uses 12-fold exaggerated attraction. The other checks
use ordinary attraction. Relative gradient error uses the Frobenius norm
over all 140,000 entries. The check also compares the unnormalized forces
bit for bit and compares score-only Z with full-gradient Z. When attraction
cancels repulsion, a small normalization error makes a larger relative
difference to the residual gradient. The measured perturbation relative to
repulsion must agree with the denominator change within rounding error.

Four paired public `smallvis()` fits per dataset ran sequentially in fresh R
processes, alternating variant order and which dataset ran first. Every fit
used pure zufft, four workers, 1,000 updates, 12-fold exaggeration for the
first 100, the openTSNE learning-rate schedule and scoring every 100 updates.
Wall time includes affinity construction from the resident neighbor list,
optimization and the package's final score. Input loading, PCA, neighbor
search, trajectory capture and validation are outside the timer. Final KL
is the objective reported by each fit using its FFT normalizer.

The machine was an Apple M2 with R 4.6.2, zufft 0.1.0 and Apple Clang 21 at
`-O2`. Each dataset has one initialization. Repetitions measure timing
variation at that start.

## Reproduce

Run from the repository root with zufft installed on the R library path.
The baseline package source is the `smallvis/` directory at `2e8927e`.
Install it and the candidate in separate libraries using the same toolchain.
`GATHER_LIB` and `PARSEVAL_LIB` name the absolute installation directories.
The dataset root defaults to `~/dev/datasets` and can be selected with
`MNIST_DATA_DIR`.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for dataset in mnist fashion
do
  Rscript --vanilla benchmarks/tsne-parseval/prepare.R "$dataset"
  R_LIBS="$GATHER_LIB:${R_LIBS:-}" Rscript --vanilla benchmarks/tsne-parseval/fit.R "$dataset" gather capture
done
Rscript --vanilla benchmarks/tsne-parseval/compare.R
```

The local `cache/` contains the inputs, reference graphs and coordinates.
The driver writes the per-checkpoint comparisons to `agreement.csv` and
the individual full-fit times and final objectives to `timings.csv`.
