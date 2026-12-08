# FFT grid, cache and threading benchmarks

The [standalone report](REPORT.md) contains the methods, numerical results and conclusions for a reader without the benchmark inputs. The programs here are developer benchmarks for the smallvis R package. Run them from the repository root.

## Inputs and builds

Use the 70,000-row saved graphs, starts, direct-gradient references and trajectory frames described in [the t-SNE cache benchmark](../tsne-kernel-cache/README.md) and [the ibUMAP benchmark](../ibumap/mnist-grid/README.md). The quality scorer uses RANN. Set `R_LIBS` to a library containing zufft and the installed smallvis dependencies. Limit the unrelated thread pools:

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
```

Install three builds in separate R library directories using the same release flags. Use revision `6341627` for the baseline. Apply `threaded-stencil.patch` to a separate copy of that revision for the t-SNE prototype, which threads the interpolation loops at all sizes. Revision `a525eef` contains the production version with a point-count cutoff and the threaded ibUMAP from `c06f713`. In the commands below, `baseline`, `production`, and `stencil` are absolute R library directories for the corresponding builds, followed on the library path by zufft and the other dependencies.

## Run

A small installation smoke check is `R_LIBS="$production:$R_LIBS" Rscript --vanilla -e 'library(smallvis); g<-Matrix::sparseMatrix(i=1:3,j=2:4,x=1,symmetric=TRUE); y<-cbind(1:4,4:1); stopifnot(identical(ibumap(g,y,6L,fft_backend="zufft",n_threads=1),ibumap(g,y,6L,fft_backend="zufft",n_threads=2)))'`.

```sh
R_LIBS="$baseline:$R_LIBS" Rscript --vanilla benchmarks/fft-followup/factorial.R
R_LIBS="$baseline:$R_LIBS" Rscript --vanilla benchmarks/fft-followup/accuracy.R
R_LIBS="$baseline:$R_LIBS" Rscript --vanilla benchmarks/fft-followup/ibumap-stretch.R
R_LIBS="$baseline:$R_LIBS" Rscript --vanilla benchmarks/fft-followup/tsne-threads.R baseline
R_LIBS="$stencil:$R_LIBS" Rscript --vanilla benchmarks/fft-followup/tsne-threads.R stencil
R_LIBS="$production:$R_LIBS" Rscript --vanilla benchmarks/fft-followup/ibumap-threads.R
R_LIBS="$production:$R_LIBS" Rscript --vanilla benchmarks/fft-followup/ibumap-stages.R
Rscript --vanilla benchmarks/fft-followup/tsne-fits.R "$baseline" "$stencil"
R_LIBS="$baseline:$R_LIBS" Rscript --vanilla benchmarks/fft-followup/small-layouts.R baseline
R_LIBS="$stencil:$R_LIBS" Rscript --vanilla benchmarks/fft-followup/small-layouts.R stencil
Rscript --vanilla benchmarks/fft-followup/tsne-fits.R "$baseline" "$stencil" --confirm
R_LIBS="$baseline:$R_LIBS" Rscript --vanilla benchmarks/fft-followup/small-layouts.R baseline --boundary
R_LIBS="$stencil:$R_LIBS" Rscript --vanilla benchmarks/fft-followup/small-layouts.R stencil --boundary
R_LIBS="$production:$R_LIBS" Rscript --vanilla benchmarks/fft-followup/small-layouts.R production --boundary
Rscript --vanilla benchmarks/fft-followup/tsne-fits.R "$baseline" "$production" --shipping
Rscript --vanilla benchmarks/tsne-kernel-cache/plot.R --compare fft-followup/cache/pca grid-1.25 rounded-grid-1.25 "Interval 1.25 · unrounded" "Interval 1.25 · rounded cache"
```

The factorial writes one row per method, start and dataset to `fits.csv` and `quality.csv`. The t-SNE scaling runs compare full frozen gradients with the one-worker reference, then check full-fit coordinates against the corresponding baseline fit. The boundary sweep compares compact layouts across builds and workers and checks every force and normalizer against the baseline. The ibUMAP fits compare all final coordinates with the saved single-worker outputs. The stage benchmark times FFT fields on the update-100 layout and scheduled attraction on its corresponding edge calendar. Attraction timing includes a private copy of the calendar on every call. The stretch replay changes one source point on the final single-bin layout and recomputes direct reference rows for each modified input. The CSVs accompanying this report contain summary measurements. Coordinates, plotted maps and individual fit files live under the ignored `cache/` directory.
