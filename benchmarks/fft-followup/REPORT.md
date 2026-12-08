# FFT repulsion in smallvis

**The best general speed/quality tradeoff we measured for zufft t-SNE was an unrounded grid interval of 1.25.** Adding the rounded cache delivered the shortest fits across three starts on each dataset, with a reproducible increase in direct KL. For ibUMAP, four workers almost halved fit time while reproducing every coordinate. A separate stress test identified a way to keep a single outlier from degrading the FFT field across an otherwise compact map.

## Methods and interpretation

We compared CPU implementations on all 70,000 MNIST digits and all 70,000 Fashion-MNIST images. Each image has 784 pixel intensities. We used the `ibumap` branch of smallvis 0.0.2.9001. The R package calls native C++ and zufft 0.1.0 for real FFTs. Timings are elapsed seconds on one Apple M2 on AC power with R 4.6.2 and Apple Clang at `-O2`. BLAS and OpenMP thread pools were limited to one. Worker counts below apply inside a fit; timed fits ran sequentially.

For t-SNE, we constructed the same sparse affinities from 45 saved exact non-self Euclidean neighbors at perplexity 15. Every timed fit verified the affinity hash. We used 1,000 updates, 12-fold early exaggeration for 100 updates, the openTSNE learning-rate rule, and scoring every 100 updates unless stated otherwise. Fit timing includes affinity construction, optimization and scoring. Independent final KL uses an all-pairs Cauchy normalizer and the original sparse affinities. Lower KL is better. Overlap@15 is the mean fraction of the 15 original pixel-space neighbors also found by exact 2D nearest-neighbor search, excluding self. Higher overlap is better.

For ibUMAP, both modes used the same fuzzy 15-neighbor graph, spectral initialization and 200 synchronous epochs per dataset. We used the constant repulsion schedule. Each head's raw repulsive vector was multiplied by five times its weighted degree divided by twice the point count, then clipped to length four before applying the learning rate. Error is the norm of the difference between the approximate and direct displacements on 256 fixed targets, divided by the norm of those direct displacements. Each direct sum includes every source. Neighborhood scores compare settings within each algorithm.

## What transferred between FFT implementations

* **ibUMAP interpolation.** On MNIST, the adaptive baseline chose 162 boxes per axis across all 200 epochs. At the start and after 10, 100 and 199 updates, single-bin displacement errors were 8.11%, 37.55%, 36.39% and 18.45%. Bilinear at the same resolution gave 0.42%, 1.36%, 1.91% and 1.15%. Halving the resolution to 81 boxes with bilinear gave 1.65%, 4.62%, 5.74% and 4.50%. At 81 boxes, single-bin alone was worse than the baseline at every checkpoint. Half-grid bilinear took 3.20 s versus 3.34 s for single-bin 162. Fashion-MNIST's late displacement error fell from 19.36% to 4.40%. Pixel-neighbor overlap went from 11.868% to 11.903% on MNIST and 12.923% to 12.923% on Fashion-MNIST. Spearman correlation on 100,000 fixed pairs went from 0.30179 to 0.30123 and from 0.61223 to 0.60981, respectively. Half-grid bilinear is opt-in.
* **Parseval for t-SNE.** With matched spread and gather weights and deposited unit mass u, the summed potential is the grid inner product of u and its convolution. We evaluate it from the Cauchy spectrum times squared Fourier amplitudes, account for the real half-spectrum, divide by grid area and subtract N. This saves one inverse FFT and a nine-node gather per particle. Across eight frozen checkpoints the largest relative differences from the spatial calculation were 1.3×10⁻¹⁴ in Z and 1.7×10⁻¹³ in the full gradient. Raw forces matched exactly. Paired fits saved 10.4% on MNIST and 9.2% on Fashion-MNIST. Unrounded Parseval is the zufft t-SNE default.
* **Kernel spectra.** We rounded physical box width upward at 64 levels per octave and used that same width for interpolation and kernel construction. The cache keys on both padded dimensions and width. At interval 1 it avoided about 73% of kernel FFTs on the PCA starts, versus 0.5% for exact-width reuse. Rounded fits were 15–16% faster in the initial benchmark. Rounding changes the mesh and the optimized embedding, so it is opt-in.
* **Three-field normalization.** For squared-Cauchy kernel K, unit field A and raw repulsion R, symmetry gives `Z = sum(A) + 2 sum_i dot(y_i, R_i) − N`. This eliminates the separate Cauchy kernel. It saved 8–9% with unrounded widths and 2–3% over cached Parseval with rounded widths. On frozen final rounded grids, Z error increased from about 0.11% to 0.25–0.27%. Full-fit direct KL changed by less than 0.0004 versus cached Parseval on the tested starts. The option is useful for gradient-heavy workflows. A three-field score-only call computes the same three fields.
* **Two prototypes.** Fusing the mass, x and y spreads and gathers kept the maps bit-identical, added roughly 33–37 MiB of native workspace on the final grids, and slowed every paired full fit (median 5–6%). A frequency-domain three-field score saved 3–4 ms per warm final score, with mixed full-fit timing changes even when scoring every ten updates. Its score-only Z differed by up to 3.4×10⁻¹² relative from the gradient call. We retained both as benchmark patches.
* **Grid width.** Replaying the PCA trajectories, intervals 1, 1.25 and 1.5 produced the same minimum-size grids at updates 0 and 100. At update 1,000, complete gradient times on MNIST were 38.0, 26.7 and 19.1 ms. Relative errors against the all-pairs gradient were 39.4%, 75.8% and 126.3%. Fashion-MNIST gave 36.7, 23.7 and 19.7 ms at 38.7%, 74.9% and 113.6% error. Attraction and repulsion largely cancel near convergence. Relative errors against the repulsive term alone were 3.7%, 7.1% and 11.9% on MNIST and 3.2%, 6.2% and 9.3% on Fashion-MNIST. At 1.25, unrounded full fits saved 24.0% and 20.8% in four paired repetitions per dataset. Direct KL moved by less than 0.001 on each PCA start. We selected 1.25 for the grid and cache comparison.

## Grid interval and rounded-cache interaction

We crossed intervals 1 and 1.25 with unrounded Parseval and the 64-level rounded cache. Each of the four settings used the same graph and three common starts per dataset. They were the original PCA start (PCA estimated on 5,000 images sampled with seed 71) and independent zero-mean Gaussian random initializations with standard deviation 0.0001 and seeds 72 and 73. We rotated method order and reversed it on the other dataset. This gave 24 fresh-process fits at four workers, using the t-SNE implementation before point-loop threading. The table gives the median across the three starts for each column. Speed savings are computed within start before taking the median.

| Dataset | Interval | Rounded cache | Median fit (s) | Median direct KL | Median overlap@15 | Median time saved vs default |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| MNIST | 1 | off | 26.82 | 2.96132 | 35.457% | — |
| MNIST | 1 | on | 22.32 | 2.98406 | 35.433% | 16.8% |
| MNIST | 1.25 | off | 21.08 | 2.96329 | 35.455% | 22.8% |
| MNIST | 1.25 | on | 17.95 | 3.01263 | 35.432% | 36.2% |
| Fashion-MNIST | 1 | off | 26.21 | 2.80572 | 33.310% | — |
| Fashion-MNIST | 1 | on | 21.35 | 2.83042 | 33.266% | 16.6% |
| Fashion-MNIST | 1.25 | off | 20.07 | 2.80647 | 33.303% | 20.4% |
| Fashion-MNIST | 1.25 | on | 17.31 | 2.86073 | 33.208% | 33.9% |

The speed gains combined on every start. At interval 1.25, caching saved a further 13–20% versus the same interval unrounded. Cache hits accounted for 69–73% of requested spectra. The combined setting consistently had the highest direct KL. Compared with interval 1.25 unrounded, rounding added 0.043–0.054 KL on MNIST and 0.054–0.056 on Fashion-MNIST. Compared with the default it lost 0.018–0.046 percentage points of pixel-neighbor overlap on MNIST and 0.043–0.102 points on Fashion-MNIST.

Unrounded 1.25 gave the better speed/quality compromise. Relative to the default its KL change ranged from +0.00093 to +0.00994 on MNIST and −0.00055 to +0.00132 on Fashion-MNIST. Overlap changed by at most 0.021 percentage points across all six comparisons. The original PCA result alone understated the largest MNIST KL penalty. On the frozen final PCA layouts at interval 1.25, turning rounding on moved full-gradient error from 75.76% to 76.21% on MNIST and from 74.88% to 76.60% on Fashion-MNIST. In the fitted PCA maps at 1.25, rounding preserved the arrangement of the digit regions and the mixed shirt, coat and pullover region. The rounded maps were more compact on common axes. The root mean square distance from the map centroid fell 7.9% on MNIST and 9.0% on Fashion-MNIST. These observations cover two related datasets on one CPU.

## Threading t-SNE

The existing zufft t-SNE implementation already parallelized the transforms and sparse attraction. With a rounded interval of 1.25, its warm final MNIST gradient took 50.3, 30.3, 20.5 and 20.0 ms at 1, 2, 4 and 8 workers. Fashion-MNIST took 44.0, 26.2, 18.8 and 17.8 ms. On the MNIST PCA start, a whole fit took 31.0, 21.5, 17.2 and 16.5 s at those worker counts. The four-worker value is the median of two fits and the others are single measurements.

We then let workers compute each particle's nine interpolation weights and read back each convolved field. These loops write disjoint outputs and each particle retains the same arithmetic order. The spread still deposits particles serially because different particles can add to the same grid cell. We held the FFT and attraction worker counts fixed to measure the extra benefit from the two changed loops.

Compact synthetic layouts showed where worker startup paid off. At four workers, parallelizing the point loops raised warm repulsion time from 0.96 to 1.10 ms for 1,024 points and from 1.17 to 1.31 ms for 8,192. At 32,768 points the benefit depended on worker count. At 49,152 points the median saving was 4–9% across 2, 4 and 8 workers. At 70,000 points it was 8–14%. The production code uses the point loops in parallel from 49,152 points up. The requested count still applies to the FFTs and attraction below that size. The cutoff is an empirical choice from this M2 sweep.

The full-fit comparison used four workers and a common PCA start. Baseline and candidate ran in alternating order within pairs. Twelve pairs used the initial prototype and six used the final implementation. Both parallelize the same loops at 70,000 points. The time columns below are medians for each build, and the savings are median within-pair percentages.

| Dataset | Grid and cache | Baseline fit | With threaded interpolation | Median time saved | Faster pairs |
| --- | --- | ---: | ---: | ---: | ---: |
| MNIST | 1, unrounded | 26.34 s | 25.85 s | 1.6% | 3/4 |
| Fashion-MNIST | 1, unrounded | 25.66 s | 25.10 s | 2.2% | 4/4 |
| MNIST | 1.25, rounded | 17.03 s | 16.59 s | 3.4% | 4/5 |
| Fashion-MNIST | 1.25, rounded | 16.94 s | 16.47 s | 3.8% | 5/5 |

Threaded interpolation won 16 of 18 pairs, including all six on the final build. Every final coordinate matrix matched its archived baseline exactly. Frozen gradient checks also matched across 1, 2, 4 and 8 workers. The default-grid gain on MNIST was small enough for run-to-run variation to reverse its sign in one pair.

## Threading ibUMAP

The original ibUMAP zufft path passed a worker count of one to every transform. Scheduled attraction also ran serially. We added `ibumap(..., n_threads = k)`. Each attraction worker owns disjoint graph columns, their edge-calendar entries and their destination displacement slots. The summation order within every head is preserved. The same requested count reaches the zufft kernel transform and the batched forward and inverse field transforms. Grid deposition still uses the original particle order. The default is one worker.

| Dataset and FFT evaluator | 1 worker | 2 workers | 4 workers | 8 workers |
| --- | ---: | ---: | ---: | ---: |
| MNIST single-bin | 3.195 s | 2.163 s | 1.684 s | 1.607 s |
| MNIST half-grid bilinear | 3.040 s | 2.143 s | 1.724 s | 1.608 s |
| Fashion-MNIST single-bin | 3.314 s | 2.221 s | 1.687 s | 1.543 s |
| Fashion-MNIST half-grid bilinear | 3.162 s | 2.156 s | 1.735 s | 1.641 s |

These are medians over three 200-epoch fits per cell, rotating worker order. All 48 final coordinate matrices reproduced their corresponding archived serial maps bit for bit. Four workers saved 43–49% of wall time. Eight gave a further 5–9% reduction in the median on this machine.

At epoch 100, going from one to four workers cut attraction from 10.42 to 3.50 ms on MNIST and 10.92 to 3.67 ms on Fashion-MNIST. These isolated calls include copying the private edge calendar. The warm single-bin repulsive field fell from 3.75 to 2.67 ms on MNIST and 3.67 to 2.67 ms on Fashion-MNIST. Half-grid bilinear fell from 3.25 to 3.00 ms and 3.33 to 3.08 ms respectively. Attraction supplied the largest measured saving. At four workers the faster single-bin fit and the more accurate bilinear displacement are separate reasons to choose between the two modes.

## ibUMAP when a single point expands the mesh

To isolate the geometry, we moved the point with largest x in each saved final single-bin layout until the overall coordinate span was 4× and 16× its original value. All other coordinates, weights and target identities stayed fixed. Each reference was recomputed directly over all 70,000 sources. At the default curve parameters, the scalar kernel is capped at 4 inside radius 0.541. On the original layouts, half-grid bilinear used width 0.47–0.48 times that radius. At 16× span it used width 3.18–3.21 times the cap radius.

| Dataset and span | Single-bin error | Half-grid bilinear error | Full-grid bilinear error | Half-grid core + exact singleton error |
| --- | ---: | ---: | ---: | ---: |
| MNIST, original | 17.25% | 4.79% | 1.11% | 4.79% |
| MNIST, 4× | 69.15% | 34.94% | 18.08% | 4.79% |
| MNIST, 16× | 89.25% | 139.42% | 28.94% | 4.79% |
| Fashion-MNIST, original | 18.65% | 4.33% | 1.13% | 4.33% |
| Fashion-MNIST, 4× | 73.29% | 32.80% | 16.40% | 4.33% |
| Fashion-MNIST, 16× | 107.66% | 125.18% | 27.41% | 4.33% |

The last column uses the known identity of the displaced point. We applied the ordinary bilinear FFT only to the other 69,999 points and added every pair involving the singleton by direct summation, updating both endpoints. That is linear extra work for one point. At 16× span this prototype used 81 boxes per axis and took 5.33 ms on MNIST and 5.25 ms on Fashion-MNIST per warm field. Using full-grid bilinear on the whole layout needed 384 boxes per axis, took 14.42 and 14.17 ms, and still had 27–29% displacement error. Each timing averages 12 warm field calls, including the R-side splitting and correction. The benchmark supplies the exceptional point. How often ordinary fits have such points and how well the correction works on groups remain open.

## Settings and next experiment

For similar 70,000-point data on this CPU, we would start with four workers. For t-SNE, an unrounded interval of 1.25 saved about one fifth of fit time with little observed change in neighborhood overlap. For ibUMAP, half-grid bilinear with four workers gave a roughly 1.7-second fit and substantially lower displacement error than single-bin. These calls show the relevant options given a t-SNE neighbor list and start, or an ibUMAP fuzzy graph and start.

```r
t_fit <- smallvis::smallvis(
  X = init, neighbors = neighbors, Y_init = init, perplexity = 15,
  method = list("tsne", repulsion = "fft", fft_backend = "zufft", grid_interval = 1.25),
  scale = FALSE, n_threads = 4
)
u_map <- smallvis::ibumap(graph, init, fft_backend = "zufft-bilinear", n_threads = 4)
```

The next FFT experiment we would prioritize is automatic treatment of a small number of outliers. Measure mesh width relative to the cap radius and the number of points stretching the mesh on naturally expanded trajectories. Then compare ordinary bilinear with a compact FFT plus direct interactions for those points, including the cost of finding them, displacement error against direct rows, and the final fit. For threading specifically, time ibUMAP's bilinear spread and gather separately. A gather can be split by target without any shared writes. The small improvement from threading the transforms on the half grid leaves the point operations worth measuring.
