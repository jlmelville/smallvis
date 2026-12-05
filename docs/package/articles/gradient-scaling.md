# Gradient scaling, momentum and early exaggeration in t-SNE

[Lambert, Lee, Couplet, and de Bodt
(PDF)](https://www.esann.org/sites/default/files/proceedings/2023/ES2023-147.pdf)
proposed a t-SNE optimization comprised of:

- whitened PCA initialization
- normalizing the gradient at each iteration
- optimizing with Nesterov momentum with a very high momentum
  coefficient of 0.995
- crucially, no early exaggeration needed

In their results, this recipe improved neighbor recall (using their
R\_{NX} AUC metric) on seven out of ten datasets (and one tie), compared
to the standard Delta-Bar-Delta (DBD) recipe, and this was with a very
generous hyperparameter scan for the DBD approach looking at
exaggeration factors between 1 and 20 and two different learning rates.

Why Nesterov momentum? The idea is that early exaggeration is kind of a
weird thing to do, and they’re right. If the idea is to allow the points
to move around freely and overcome repulsions, the authors suggest a
high momentum coefficient. That motivates momentum, but why Nesterov?
They don’t get into that, beyond saying that it makes “(nonstochastic)
gradient descent converge faster”. The theoretical guarantees don’t hold
for the way that Nesterov is used in this paper, though.

This whole setup seems most intriguing, so in this article we are going
to dig into this a bit. The largest dataset they tested was around
24,000 items, so I wanted to see how this recipe would perform on larger
datasets. Also, I was curious about what the effect of the gradient
scaling was versus Nesterov momentum. Finally, they also didn’t show any
of the maps, so I wanted to give the final output a bit of an eyeball.

## Datasets

The datasets I looked at:

- COIL-20 (1,440 images). This is a small dataset, but it’s also in the
  Lambert paper so it’s a bridge between their work and this article.
- Tasic 2018 after applying PCA to 100 dimensions (23,822 items)
- Fashion-MNIST (70,000 items)
- MNIST (70,000 items)
- Mammoth (50,000 items)
- 20 Newsgroups (18,846 items), in the dense format prepared in the
  PaCMAP repository.

Read more about them at [the uwot examples
page](https://jlmelville.github.io/uwot/articles/umap-examples.html).
The [snedata](https://github.com/jlmelville/snedata) package contains
some of these datasets in a convenient format for downloading.

## Methods

I used the following hyperparameters:

- Perplexity `30`
- For non-RMS scaling the learning rate is \eta = N/(4\alpha) where N is
  the number of points and \alpha is the current exaggeration factor.
  This is used by
  [openTSNE](https://github.com/pavlin-policar/openTSNE). The extra
  factor of 4 is to account for differences in how the learning rate is
  used in smallvis versus openTSNE.
- For RMS scaling, the learning rate is \eta = 1, as used in the Lambert
  paper. Whether it would be useful to integrate an exaggeration-aware
  learning rate given that we explicitly rescale the gradient is a
  separate question. I don’t want to have the scope of this
  investigation sprawl into incomprehensibility, so I don’t interrogate
  that here.
- Early exaggeration factor (\alpha) `12`
- Early exaggeration duration `250`
- For calculating the forces, I used a hybrid
  [FFT](https://doi.org/10.1038/s41592-018-0308-4)/
  [tree](https://jmlr.org/papers/v15/vandermaaten14a.html) algorithm
  (using the dual-tree variant). I am very confident this has no
  meaningful effect on the results and you would get the same results
  with e.g. pure Barnes-Hut or FFT.

## Gradient scaling

Lambert et al. multiply the t-SNE gradient for each point i by a single
factor computed from the gradient of the whole embedding. In their
notation, the scaled gradient is

\frac{\sqrt{2N}}{100 \lVert \nabla_X C\_{\mathrm{t\text{-}SNE}}
\rVert_2} \\\nabla\_{x_i} C\_{\mathrm{t\text{-}SNE}}.

I find the following formulation a bit easier to understand: Let G be
the full gradient matrix, with one row per point and one column per
embedding coordinate. In two dimensions there are 2N entries, so their
root mean square is

\operatorname{RMS}(G) = \sqrt{\frac{1}{2N}\sum\_{i=1}^{N}\sum\_{j=1}^{2}
G\_{ij}^{2}} = \frac{\lVert G\rVert_F}{\sqrt{2N}}.

Now we can rewrite Lambert’s multiplier directly:

\frac{\sqrt{2N}}{100\lVert G\rVert_F} = \frac{1}{100}\\\frac{1}{\lVert
G\rVert_F/\sqrt{2N}} = \frac{0.01}{\operatorname{RMS}(G)}.

Lambert’s formulation therefore normalizes the gradient to have an RMS
of 0.01 before it enters the optimization. For DBD you can apply the
same normalization as part of its optimization.

Why do this? I’ll be honest, the paper doesn’t go into a lot of detail,
but says it’s “to keep a steady learning rate across data sets of varied
sizes” and “this scaling term yields better experimental results and
complies with the documented recommendation of increasing the learning
rate of t-SNE with the data set size”. The scaling to 0.01 is described
as empirical.

## A slight modification to the Nesterov momentum

I promise this doesn’t affect the results meaningfully, but the version
of Nesterov momentum used by Lambert is the “lookahead” version
originally proposed by [Sutskever et
al. (2013)](https://proceedings.mlr.press/v28/sutskever13.html). I have
written on this [at great
length](https://jlmelville.github.io/mize/articles/nesterov.html), but
the short version is that you can also derive a version where the
gradient is computed at the current point, which is a lot more
convenient for use in smallvis and this is what I use in these
experiments. Results are entirely equivalent, except that the output
coordinates are a half-step different to the lookahead version. After
1000 iterations, I can assure you that the effect is negligible. And
anyway this makes the results more consistent with DBD.

## The comparison

We’ll look at all eight combinations of three choices on each of six
datasets. Each run got 1,000 updates and the same unit-SD PCA start
within its dataset.

| Choice | Settings |
|:---|:---|
| Optimizer | DBD with its usual gains and momentum 0.5 then 0.8 after update 250, or current-gradient Nesterov with momentum 0.995 throughout |
| Gradient step | Raw gradient times N/(4\alpha), or gradient normalized to RMS 0.01 before gains or momentum |
| Early exaggeration (EE) | Ordinary attraction throughout, or 12-fold attraction for updates 1–250 |

### Quality measures

Apart from eyeballing the maps, I evaluated the quality of the embedding
with these measures:

- **Raw KL** is the t-SNE objective at the final coordinates with
  exaggeration turned off. The hybrid method estimates the normalization
  constant using the FFT or the dual tree.
- **30-NN** is the mean percentage of the 30 input neighbors recovered
  in the embedding, using all observations, the supplied input neighbor
  graph, exact output neighbors, and `quadra::nbr_pres_knn()`. Uniformly
  rescaling a finished map preserves its neighbor order.
- **R\_{\rm NX} AUC** is the paper’s chance-corrected neighborhood
  retrieval measure averaged across all neighborhood sizes with weights
  proportional to 1/k. I used `quadra::exact_rank_profiles()` on 512
  randomly chosen query points per dataset. For `coil20` only, I also
  calculated the AUC using all 1,440 query points so we can compare with
  the Lambert results.

The KL divergence comes out of smallvis directly. For the others, I used
my package [quadra](https://jlmelville.github.io/quadra/).

## Example commands

``` r

# get X from somewhere, this is your data matrix

# standard DBD with early exaggeration and no gradient scaling
set.seed(42)
dbd <- smallvis(
  X,
  nn = "approximate",
  method = list("tsne", repulsion = "hybrid"),
  scale = FALSE,
  Y_init = "spca",
  Y_init_sdev = 1,
  perplexity = 30,
  n_threads = 6,
  max_iter = 1000,
  tol = 0,
  epoch_callback = FALSE,
  ret_extra = TRUE,
  exaggeration_factor = 12,
  stop_lying_iter = 250,
  mom_switch_iter = 250,
  eta = "openTSNE"
)
sum(dbd$costs) # Final KL for the embedding in dbd$Y

# Lambert's Nesterov method with RMS scaling and no early exaggeration
set.seed(42)
lambert <- smallvis(
  X,
  nn = "approximate",
  method = list("tsne", repulsion = "hybrid"),
  scale = FALSE,
  Y_init = "spca",
  Y_init_sdev = 1,
  perplexity = 30,
  n_threads = 6,
  max_iter = 1000,
  tol = 0,
  epoch_callback = FALSE,
  ret_extra = TRUE,
  opt = list("nag", eta = 1, mu = 0.995, scale_grad = 0.01)
)
sum(lambert$costs)

# DBD with gradient scaling
set.seed(42)
dbd_rms <- smallvis(
  X,
  nn = "approximate",
  method = list("tsne", repulsion = "hybrid"),
  scale = FALSE,
  Y_init = "spca",
  Y_init_sdev = 1,
  perplexity = 30,
  n_threads = 6,
  max_iter = 1000,
  tol = 0,
  epoch_callback = FALSE,
  ret_extra = TRUE,
  exaggeration_factor = 12,
  stop_lying_iter = 250,
  mom_switch_iter = 250,
  opt = list("dbd", eta = 1, scale_grad = 0.01)
)
sum(dbd_rms$costs)

# reusing neighbors
nn <- rnndescent::rnnd_knn(X, k = 91, n_threads = 6)
# use `neighbors = nn` instead of `nn = "approximate"`
```

## Results

DBD is on the top row and Nesterov on the bottom. The first two columns
use the raw gradient and the last two use RMS normalization. Within each
pair, the left map has early exaggeration off and the right map has it
on. All eight maps are aligned to the raw DBD map with early
exaggeration (top row, second column).

Bold marks the lowest KL, the highest 30-NN overlap and the highest AUC
in each table.

### COIL-20

[![Eight COIL-20 maps colored by object. Several objects trace loops,
while some nearby trajectories
overlap.](figures/gradient-scaling/coil20.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/coil20.png)

| Optimizer | Gradient | EE  |        KL | 30-NN (%) |  AUC (512) |  AUC (all) |
|:----------|:---------|:----|----------:|----------:|-----------:|-----------:|
| DBD       | raw      | off |     0.397 | **76.71** |     0.6483 |     0.6602 |
| DBD       | raw      | on  |     0.393 |     75.69 |     0.6484 |     0.6587 |
| DBD       | RMS      | off |     0.393 |     76.59 |     0.6483 |     0.6574 |
| DBD       | RMS      | on  |     0.392 |     75.67 |     0.6473 |     0.6567 |
| Nesterov  | raw      | off |     0.463 |     74.90 | **0.6525** | **0.6605** |
| Nesterov  | raw      | on  |     0.409 |     74.46 |     0.6354 |     0.6438 |
| Nesterov  | RMS      | off |     0.390 |     75.94 |     0.6430 |     0.6515 |
| Nesterov  | RMS      | on  | **0.380** |     75.50 |     0.6403 |     0.6488 |

All the maps look fine. I can’t really say that one is better than the
other. So let’s take a look at the numbers.

Nesterov with RMS scaling and no early exaggeration does outperform DBD
without RMS scaling and early exaggeration. Not really seeing a huge
difference in the neighbor preservation values here or the AUC values.
But that’s also true for the Lambert paper where the AUC values differ
only by 0.01. RMS scaling does always help in this dataset, but Nesterov
needs the RMS scaling to outperform DBD. Also, early exaggeration always
helps, even with Nesterov and RMS scaling.

While we are here, we should also see how the AUC values compare to the
Lambert paper. The exact values are in the `AUC (all)` column. Their
Table 1 indicates that DBD without RMS scaling and no early exaggeration
produced slightly lower AUC values than the Nesterov + RMS scaling
without early exaggeration, 0.663 vs 0.671. But for my run I get 0.660
vs 0.652. The gap is very similar but in the opposite direction. The
Lambert paper reports that the COIL-20 dataset they use only has 1,024
features, while the one I used has 16,384. Given how small these
differences are across all metrics, I am unconcerned.

Also let’s just see if the random-sampling AUC approach is doing ok. You
can see those numbers in the `AUC (512)` column. This gives ranges
between 0.64-0.65 so it looks to me that the sampling approach is not
going to give misleading numbers. It’s fair to note that compared to the
exact results, the random-sampling approach changes the ordering between
close pairs, but the overall spread of numbers is sufficiently small
that I wouldn’t be reading much into those differences anyway. In the
remaining tables, only the random-sampling approach is used and is
labeled as `AUC`.

For the rest of these datasets, the trends around AUC and neighbor
preservation seem very similar and the numbers don’t change a huge
amount, so given that KL is the cost function being directly optimized,
I’ll be judging success by the KL values going down.

Onto some larger datasets now. Do these trends hold up?

### Tasic 2018

[![Eight maps colored by cell
cluster.](figures/gradient-scaling/tasic2018pca100.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/tasic2018pca100.png)

| Optimizer | Gradient | EE  |        KL | 30-NN (%) |        AUC |
|:----------|:---------|:----|----------:|----------:|-----------:|
| DBD       | raw      | off |     1.561 | **46.40** |     0.4734 |
| DBD       | raw      | on  |     1.551 |     46.29 |     0.4902 |
| DBD       | RMS      | off |     1.569 |     46.31 |     0.4755 |
| DBD       | RMS      | on  |     1.557 |     46.34 |     0.4886 |
| Nesterov  | raw      | off |     1.416 |     45.53 |     0.4882 |
| Nesterov  | raw      | on  |     1.405 |     45.71 |     0.4876 |
| Nesterov  | RMS      | off |     1.396 |     45.68 | **0.5006** |
| Nesterov  | RMS      | on  | **1.382** |     45.77 |     0.4976 |

The data maps show a more distinct difference between Nesterov and DBD
here. The Nesterov results show smaller, more compressed clusters. I’ve
seen this before when running t-SNE for very large numbers of
iterations, so this could be a sign that Nesterov is doing a better job
of optimizing t-SNE and its KL objective should be lower. You’ll have to
take my word for it that I formulated this hypothesis before looking at
the KL results.

The KL results are again noticeably lower for Nesterov than DBD. RMS
scaling is again a bit mixed: for DBD it doesn’t help, but it clearly
helps Nesterov. Once again however, early exaggeration always leads to
lower KL values for both Nesterov and DBD.

I wouldn’t say most of this is apparent from the maps though.

### Fashion-MNIST

[![Eight maps colored by clothing
class.](figures/gradient-scaling/fashion.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/fashion.png)

| Optimizer | Gradient | EE  |        KL | 30-NN (%) |        AUC |
|:----------|:---------|:----|----------:|----------:|-----------:|
| DBD       | raw      | off |     2.575 |     32.85 |     0.4118 |
| DBD       | raw      | on  |     2.564 |     32.80 |     0.4065 |
| DBD       | RMS      | off |     2.587 | **32.87** |     0.4098 |
| DBD       | RMS      | on  |     2.571 |     32.80 |     0.4041 |
| Nesterov  | raw      | off |     2.330 |     32.19 | **0.4383** |
| Nesterov  | raw      | on  |     2.316 |     32.31 |     0.4101 |
| Nesterov  | RMS      | off |     2.323 |     32.26 |     0.4342 |
| Nesterov  | RMS      | on  | **2.288** |     32.35 |     0.4210 |

Same story here. Nesterov is better than DBD, RMS helps Nesterov but not
DBD, and early exaggeration always helps.

### MNIST

[![Eight MNIST maps colored by handwritten
digit.](figures/gradient-scaling/mnist.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/mnist.png)

Surely the most t-SNE-d dataset of all time. Let’s just take a look at
the maps and make sure there is nothing up with them… ugh. Look at all
the non-exaggerated maps. Several digit classes are all broken up. This
is the poster child for why you use early exaggeration. Nesterov with
RMS scaling is certainly not enough to fix this. If you showed me any of
those I’d say to you “yeah, you might want to try early exaggeration”.

| Optimizer | Gradient | EE  |        KL | 30-NN (%) |        AUC |
|:----------|:---------|:----|----------:|----------:|-----------:|
| DBD       | raw      | off |     2.830 |     33.13 |     0.3618 |
| DBD       | raw      | on  |     2.775 |     33.16 |     0.3561 |
| DBD       | RMS      | off |     2.824 |     33.16 |     0.3609 |
| DBD       | RMS      | on  |     2.778 | **33.20** |     0.3588 |
| Nesterov  | raw      | off |     2.571 |     32.37 |     0.3830 |
| Nesterov  | raw      | on  |     2.451 |     32.47 |     0.3816 |
| Nesterov  | RMS      | off |     2.539 |     32.60 | **0.3849** |
| Nesterov  | RMS      | on  | **2.447** |     32.52 |     0.3835 |

But I don’t know if you could tell there was a problem from looking at
these numbers. The broad trends are the same as with Fashion-MNIST.
There is a lesson here. Note also that the AUC unerringly picks the maps
without early exaggeration in all pairwise comparisons here.

### Mammoth

[![Eight maps colored by Mammoth cluster
ID.](figures/gradient-scaling/mammoth50k.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/mammoth50k.png)

| Optimizer | Gradient | EE  |        KL | 30-NN (%) |        AUC |
|:----------|:---------|:----|----------:|----------:|-----------:|
| DBD       | raw      | off |     0.970 |     78.92 |     0.6649 |
| DBD       | raw      | on  |     0.986 |     79.00 |     0.6647 |
| DBD       | RMS      | off |     0.973 |     78.93 |     0.6621 |
| DBD       | RMS      | on  |     0.993 |     78.94 |     0.6638 |
| Nesterov  | raw      | off |     0.651 |     79.70 |     0.6934 |
| Nesterov  | raw      | on  |     0.692 |     79.57 |     0.6684 |
| Nesterov  | RMS      | off |     0.627 | **80.03** | **0.6998** |
| Nesterov  | RMS      | on  | **0.624** |     79.87 |     0.6954 |

After those upsetting MNIST maps, there are no further revelations in
this dataset, although visually the mammoth is not having a good time in
either setting (probably a larger perplexity is called for here).
Nesterov with RMS and early exaggeration produces the lowest KL values
again, although here is an example where turning on early exaggeration
actually hurts the KL values in all cases except Nesterov with RMS
scaling.

### 20 Newsgroups

[![Eight maps colored by
newsgroup.](figures/gradient-scaling/ng20pacmap.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/ng20pacmap.png)

| Optimizer | Gradient | EE  |        KL | 30-NN (%) |        AUC |
|:----------|:---------|:----|----------:|----------:|-----------:|
| DBD       | raw      | off |     2.357 |     35.35 |     0.3226 |
| DBD       | raw      | on  |     2.284 | **35.79** |     0.3244 |
| DBD       | RMS      | off |     2.352 |     35.49 |     0.3237 |
| DBD       | RMS      | on  |     2.297 |     35.77 |     0.3243 |
| Nesterov  | raw      | off |     2.360 |     33.74 |     0.3229 |
| Nesterov  | raw      | on  |     2.180 |     35.21 |     0.3361 |
| Nesterov  | RMS      | off |     2.300 |     34.42 |     0.3324 |
| Nesterov  | RMS      | on  | **2.173** |     35.31 | **0.3389** |

Same pattern as with Fashion-MNIST in this dataset. Nesterov + RMS
scaling + early exaggeration produces the lowest KL values.

### Does the Nesterov half-step matter?

I said that using the non-lookahead version of Nesterov momentum was not
going to affect results. I checked and indeed it doesn’t: across all the
Nesterov fits, scoring the paper’s half-step coordinates in place of the
current coordinates changes KL by less than 0.00011, 30-NN by less than
0.0047 percentage points and sampled AUC by less than 0.00028. I am a
man of my word.

## Conclusions

Hats partially off to Lambert and co-workers. It does seem they are onto
something with RMS scaling and the Nesterov momentum optimizer and it
holds up with larger datasets. That said, I wouldn’t be turning off
early exaggeration, because it’s always better to have it when combined
with Nesterov and RMS scaling. In fact Nesterov + RMS scaling + early
exaggeration gives the lowest KL divergence for all six datasets. From
this evaluation, it would be hard to argue against it being the default
choice for t-SNE.

And we have to talk about those MNIST maps. **You have to look at the
maps** when you are evaluating t-SNE results. The rest of the datasets
look ok without it, but MNIST provides very solid evidence that early
exaggeration is not something you can skip. It’s unfortunate the Lambert
paper didn’t provide any visualizations of the maps, because maybe there
is some other setting I missed that would have made a difference. But I
don’t think there is. I think we’re stuck with early exaggeration even
with Nesterov and RMS scaling. This is a bit of a problem because
“without early exaggeration” isn’t just in the abstract, it’s in the
title of the paper.

In the same vein, I would caution against the AUC and neighbor
preservation values as a proxy for the quality of the embedding. Only
once is the best AUC associated with the lowest KL, and the best 30-NN
is *never* associated with the lowest KL. The sort of variance in the
results we see here would fall in the “performing about the same”
category. The largest spreads in neighbor preservation are seen in the
20 Newsgroups and COIL-20 datasets, but I would challenge you to really
conclude from the visualized maps that there is much difference in terms
of the conclusions you would draw from those embeddings.

Meanwhile for DBD, it doesn’t seem like RMS scaling helps much or at
least not with the empirical 0.01 scaling factor.

Visually, and looking at neighbor preservation, it doesn’t seem like you
lose anything by using RMS scaling and Nesterov momentum, you don’t get
a worse visualization or outliers, as long as you use early
exaggeration. The only downside is if you don’t like the look of the
more converged t-SNE result, but then you’re saying you don’t really
like what optimizing the KL divergence gives you. In which case you can
just stop optimizing early: in all the datasets here, 500 iterations of
Nesterov + RMS scaling + early exaggeration beats the KL divergences of
the DBD results after 1000 iterations.

Here’s an example with `Mammoth`, which to my eyes gave the biggest
difference in embedding between the two optimizers:

[![Mammoth maps after 1,000 iterations of raw DBD (left) and 500
iterations of RMS Nesterov
(right).](figures/gradient-scaling/mammoth-500-vs-1000.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/mammoth-500-vs-1000.png)

Timings here are averages of two runs per optimizer using six threads,
and you can see that the Nesterov plot is much faster to compute but
with a quality much closer to the DBD plot than the Nesterov examples
for 1000 iterations shown in the Results section. But even at 500
iterations, the KL divergence is lower for Nesterov than DBD at this
point in the optimization. For further speed improvements, you can also
spend less time in the early exaggeration phase. On all six datasets,
Nesterov + RMS with `exaggeration_factor = 12`, `stop_lying_iter = 100`
and `max_iter = 400` reached a lower KL divergence than any of the DBD
runs at 1,000 iterations.
