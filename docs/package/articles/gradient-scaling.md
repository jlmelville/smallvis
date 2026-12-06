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
  separate question, which we’ll look at later.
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
  opt = list("dbd", eta = 1, mom_switch_iter = 250, scale_grad = 0.01)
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

Fashion-MNIST has some clear clusters, but a lot of overlap. For the DBD
results, you can see that the yellow/brown clusters (sandals and
sneakers) on the right and also the blue/yellow clusters (bags and
sandals) get more cohesive when early exaggeration is turned on. But for
the Nesterov results, all the maps lack the cohesive clusters that the
DBD + early exaggeration produces. For the Nesterov result without RMS
scaling, early exaggeration even breaks up the trouser cluster (orange
at the top).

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

But the numbers in this table don’t really alert you to the situation
with the maps. It’s more of the same story we saw with the previous
datasets: In terms of KL divergence, Nesterov is better than DBD, RMS
helps Nesterov but not DBD, and early exaggeration always helps.

There’s a lesson here: you have to look at the maps when you are
evaluating t-SNE results. A lower KL divergence doesn’t always mean a
better embedding. And I am not sure the neighbor preservation or the AUC
values are doing a good job of alerting you to the situation either.

### MNIST

[![Eight MNIST maps colored by handwritten
digit.](figures/gradient-scaling/mnist.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/mnist.png)

Surely the most t-SNE’d dataset of all time. So any visual distortions
should be obvious. And we have a similar problem here as with
Fashion-MNIST. For the non-exaggerated maps, several digit classes are
all broken up. This is the poster child for why you use early
exaggeration.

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

Once again, the numbers in the tables don’t tell you there is a problem
with the visualization. The broad trends are the same as with
Fashion-MNIST. Note also that the AUC unerringly picks the maps without
early exaggeration in all pairwise comparisons here.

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
holds up with larger datasets, but visually it’s clear that you have to
use early exaggeration. And the quantitative results support this:
Nesterov + RMS scaling + early exaggeration gives the lowest KL
divergence for all six datasets. From this evaluation, if it wasn’t for
the Fashion-MNIST results, it would be hard to argue against it being
the default choice for t-SNE.

It’s unfortunate the Lambert paper didn’t provide any visualizations of
the maps, because maybe there is some other setting I missed that would
have made a difference. But I don’t think there is. I think we’re stuck
with early exaggeration even with Nesterov and RMS scaling. This is a
bit of a problem because “without early exaggeration” isn’t just in the
abstract, it’s in the title of the paper.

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

## Settings for Early Exaggeration

This Nesterov + RMS scaling + early exaggeration is so close to
greatness. But the Fashion-MNIST results are a fly in the ointment. Can
we fix it? Often when clusters get broken up, the rot has set in during
the early exaggeration phase. And because the Lambert paper advocates
turning off early exaggeration with Nesterov and RMS scaling, we can’t
look to it for guidance on settings. But that means there is perhaps
some low-hanging fruit to be had by tweaking the early exaggeration
settings. Given how quickly the Nesterov optimizer converges, I’d
propose the following ideas:

- Maybe you need to use a lower learning rate (that’s what the openTSNE
  learning rate does).
- Maybe you need to use a lower momentum.
- Maybe you need to do early exaggeration for a shorter number of
  iterations: I’ve noticed that in some cases, too much time spent in
  early exaggeration can cause the cost function to start going up which
  might well cause distortions in the embedding that may persist
  throughout the rest of the optimization.

## Early exaggeration settings for RMS-scaled Nesterov

These are the parameters I settled on. For this grid I’ll look only at
RMS-scaled Nesterov.

| Parameter            | During early exaggeration | After early exaggeration   |
|:---------------------|:--------------------------|:---------------------------|
| Updates              | First 100 or 250          | Remaining updates to 1,000 |
| Exaggeration factor  | 12                        | 1                          |
| Learning rate (\eta) | 1 or 1/12                 | 1                          |
| Momentum (\mu)       | 0.995 or 0.9              | 0.995                      |

Below is how it would look with `smallvis` if you want to run it
yourself. You can provide a callback to the optimizer `eta` and `mu`
parameters to allow them to have a schedule. The `mom_switch_iter` and
other momentum-related parameters in the top-level `smallvis` parameters
are only for default DBD optimization, so if you provide a custom
optimizer, those get ignored.

``` r

# Compute the neighbors once and reuse them across settings.
set.seed(42)
nn <- rnndescent::rnnd_knn(X, k = 91, n_threads = 6)

# These are the parameters for one of the eight settings.
ee_updates <- 100
ee_eta <- 1 / 12
ee_mu <- 0.9

set.seed(42)
fit <- smallvis(
  X,
  neighbors = nn,
  method = list("tsne", repulsion = "hybrid"),
  scale = FALSE,
  Y_init = "spca",
  Y_init_sdev = 1,
  perplexity = 30,
  n_threads = 6,
  exaggeration_factor = 12,
  stop_lying_iter = ee_updates,
  opt = list(
    "nag",
    eta = function(i) if (i <= ee_updates) ee_eta else 1,
    mu = function(i) if (i <= ee_updates) ee_mu else 0.995,
    scale_grad = 0.01
  ),
  max_iter = 1000,
  tol = 0,
  epoch_callback = FALSE,
  ret_extra = TRUE
)
sum(fit$costs)
```

In the results I’m also not going to show the AUC values, and I’ll round
neighbor preservation to the nearest whole percentage point. Bold values
include ties at the precision shown.

Maps are aligned to the [raw DBD maps with early
exaggeration](#results).

For completeness, I’ll show results for all six datasets. Fashion-MNIST
and MNIST are the two where I’d look closely at the maps.

### COIL-20

[![COIL-20 maps colored by
object.](figures/gradient-scaling/coil20-ee.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/coil20-ee.png)

| EE updates | EE learning rate | EE momentum |        KL | 30-NN (%) |
|-----------:|-----------------:|------------:|----------:|----------:|
|        100 |                1 |       0.995 | **0.378** |    **76** |
|        100 |                1 |         0.9 |     0.382 |    **76** |
|        100 |             1/12 |       0.995 |     0.390 |    **76** |
|        100 |             1/12 |         0.9 |     0.393 |        75 |
|        250 |                1 |       0.995 |     0.380 |        75 |
|        250 |                1 |         0.9 |     0.382 |        75 |
|        250 |             1/12 |       0.995 |     0.382 |    **76** |
|        250 |             1/12 |         0.9 |     0.384 |        75 |

### Tasic 2018

[![Tasic 2018 maps colored by cell
cluster.](figures/gradient-scaling/tasic2018pca100-ee.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/tasic2018pca100-ee.png)

| EE updates | EE learning rate | EE momentum |        KL | 30-NN (%) |
|-----------:|-----------------:|------------:|----------:|----------:|
|        100 |                1 |       0.995 |     1.369 |    **46** |
|        100 |                1 |         0.9 | **1.364** |    **46** |
|        100 |             1/12 |       0.995 |     1.370 |    **46** |
|        100 |             1/12 |         0.9 |     1.372 |    **46** |
|        250 |                1 |       0.995 |     1.382 |    **46** |
|        250 |                1 |         0.9 |     1.366 |    **46** |
|        250 |             1/12 |       0.995 |     1.370 |    **46** |
|        250 |             1/12 |         0.9 |     1.370 |    **46** |

### Fashion-MNIST

[![Fashion-MNIST maps colored by clothing
class.](figures/gradient-scaling/fashion-ee.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/fashion-ee.png)

Ok so we return to the scene of the crime. Do any of these maps hold up
compared to the DBD results? Yes, some of them do. The results where we
stop exaggerating at 100 iterations look very consistent, with one
slight breakup of the sandal cluster for the learning rate 1, momentum
0.995 result. With the longer exaggeration phase, a momentum of 0.9
seems necessary.

| EE updates | EE learning rate | EE momentum |        KL | 30-NN (%) |
|-----------:|-----------------:|------------:|----------:|----------:|
|        100 |                1 |       0.995 | **2.270** |    **32** |
|        100 |                1 |         0.9 |     2.272 |    **32** |
|        100 |             1/12 |       0.995 |     2.276 |    **32** |
|        100 |             1/12 |         0.9 |     2.284 |    **32** |
|        250 |                1 |       0.995 |     2.288 |    **32** |
|        250 |                1 |         0.9 |     2.277 |    **32** |
|        250 |             1/12 |       0.995 |     2.282 |    **32** |
|        250 |             1/12 |         0.9 |     2.277 |    **32** |

### MNIST

[![MNIST maps colored by
digit.](figures/gradient-scaling/mnist-ee.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/mnist-ee.png)

For MNIST, stopping early exaggeration at 100 iterations looks like a
less solid choice than it is with Fashion-MNIST. In the top-right map
(learning rate 1/12, momentum 0.9), the 4s and 9s mix. In that map and
the one to its left (momentum 0.995), you can also see the yellow 5
cluster separating a small group of blue 8s from the rest.

| EE updates | EE learning rate | EE momentum |        KL | 30-NN (%) |
|-----------:|-----------------:|------------:|----------:|----------:|
|        100 |                1 |       0.995 |     2.438 |    **33** |
|        100 |                1 |         0.9 | **2.429** |    **33** |
|        100 |             1/12 |       0.995 |     2.462 |    **33** |
|        100 |             1/12 |         0.9 |     2.465 |    **33** |
|        250 |                1 |       0.995 |     2.447 |    **33** |
|        250 |                1 |         0.9 |     2.436 |    **33** |
|        250 |             1/12 |       0.995 |     2.434 |    **33** |
|        250 |             1/12 |         0.9 |     2.437 |    **33** |

### Mammoth

[![Mammoth maps colored by cluster
ID.](figures/gradient-scaling/mammoth50k-ee.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/mammoth50k-ee.png)

| EE updates | EE learning rate | EE momentum |        KL | 30-NN (%) |
|-----------:|-----------------:|------------:|----------:|----------:|
|        100 |                1 |       0.995 |     0.608 |    **80** |
|        100 |                1 |         0.9 | **0.607** |    **80** |
|        100 |             1/12 |       0.995 |     0.613 |    **80** |
|        100 |             1/12 |         0.9 |     0.625 |    **80** |
|        250 |                1 |       0.995 |     0.624 |    **80** |
|        250 |                1 |         0.9 |     0.610 |    **80** |
|        250 |             1/12 |       0.995 |     0.613 |    **80** |
|        250 |             1/12 |         0.9 |     0.619 |    **80** |

### 20 Newsgroups

[![20 Newsgroups maps colored by
newsgroup.](figures/gradient-scaling/ng20pacmap-ee.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/ng20pacmap-ee.png)

| EE updates | EE learning rate | EE momentum |        KL | 30-NN (%) |
|-----------:|-----------------:|------------:|----------:|----------:|
|        100 |                1 |       0.995 |     2.212 |    **35** |
|        100 |                1 |         0.9 |     2.164 |    **35** |
|        100 |             1/12 |       0.995 |     2.243 |    **35** |
|        100 |             1/12 |         0.9 |     2.186 |    **35** |
|        250 |                1 |       0.995 |     2.173 |    **35** |
|        250 |                1 |         0.9 | **2.158** |    **35** |
|        250 |             1/12 |       0.995 |     2.225 |    **35** |
|        250 |             1/12 |         0.9 |     2.165 |    **35** |

Having got to the end of all that, I think a safe choice during early
exaggeration is to keep the learning rate at 1 (a lot of the broken up
clusters are associated with the learning rate dropping to 1/12), reduce
the momentum to 0.9 during early exaggeration, but to keep the full 250
iterations of exaggeration.

## Bonus datasets

But I want to be sure those suggestions hold up, so here are two other
datasets with some fairly noticeable clusters, Kuzushiji-MNIST (70,000
examples) and Macosko 2015 with 100 PCs (44,808 examples). Once again
the [uwot UMAP
examples](https://jlmelville.github.io/uwot/articles/umap-examples.html)
can provide more details. The two settings I think are worth trying are
exaggeration for 100 iterations keeping the momentum at 0.995, and
exaggeration for 250 iterations with the momentum dropped to 0.9 during
that period. We’ll also compare this output to the DBD results.

### Kuzushiji-MNIST

[![Kuzushiji-MNIST maps colored by character
class.](figures/gradient-scaling/kuzushiji-ee.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/kuzushiji-ee.png)

| Optimizer      | EE updates | Momentum during → after EE |        KL | 30-NN (%) |
|:---------------|-----------:|:---------------------------|----------:|----------:|
| DBD (raw)      |        250 | 0.5 → 0.8                  |     2.627 |    **34** |
| Nesterov (RMS) |        100 | 0.995 → 0.995              | **2.295** |        33 |
| Nesterov (RMS) |        250 | 0.9 → 0.995                |     2.301 |        33 |

The purple class 4 cluster in the lower-middle of the map is cohesive in
the DBD and the 250 iteration early exaggeration result. So I consider
that more evidence that the 250 exaggeration duration with the momentum
at 0.9 is a good setting, although the KL divergence is not as low.

### Macosko 2015 (100 PCs)

[![Macosko 2015 (100 PCs) maps colored by annotated cell
type.](figures/gradient-scaling/macosko2015pca100-ee.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/macosko2015pca100-ee.png)

| Optimizer      | EE updates | Momentum during → after EE |        KL | 30-NN (%) |
|:---------------|-----------:|:---------------------------|----------:|----------:|
| DBD (raw)      |        250 | 0.5 → 0.8                  |     4.004 |    **17** |
| Nesterov (RMS) |        100 | 0.995 → 0.995              |     3.872 |        16 |
| Nesterov (RMS) |        250 | 0.9 → 0.995                | **3.840** |        16 |

Neither Nesterov result is exactly like the DBD result, but the 250
iteration setting gives a map that looks closer and there doesn’t seem
to be a lot of egregious cluster-splitting.

## Bonus conclusions

Having looked at early exaggeration settings in detail, my
recommendations for Nesterov with RMS scaling are:

- do early exaggeration for 250 iterations.
- drop the momentum to 0.9 during early exaggeration.
- increase the momentum back to 0.995 after early exaggeration.
- keep the learning rate at 1.

At that point it’s a very powerful recipe for generating good t-SNE
embeddings. The only downside is if you don’t like the look of the more
converged t-SNE result. In that case, you can just stop optimizing early
and get a DBD-like result in much fewer iterations. Here’s an example
with the Mammoth dataset, which to my eyes gave the biggest difference
in embedding between the two optimizers in the Results section:

[![Mammoth after 1,000 updates of raw DBD and 500 of RMS-scaled
Nesterov.](figures/gradient-scaling/mammoth-500-vs-1000.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/mammoth-500-vs-1000.png)

| Optimizer | Updates |        KL | 30-NN (%) | Mean optimization time (s) |
|:----------|--------:|----------:|----------:|---------------------------:|
| DBD       |   1,000 |     0.985 |    **79** |                       30.5 |
| Nesterov  |     500 | **0.722** |    **79** |                   **13.2** |

Timings here are averages of two runs per optimizer using six threads.
To my eye, the Nesterov map at 500 iterations looks closer to the DBD
map than it does after 1,000 iterations with the same settings. You can
see the 1,000-iteration map in the bottom row, second column of the
[Mammoth early exaggeration results](#mammoth50k-ee-settings). Even at
500 iterations, Nesterov already has a lower KL divergence than DBD at
1,000, and it took less than half the optimization time.

## Does Nesterov still need RMS scaling?

I really thought we were done. But if better early exaggeration settings
helped RMS-scaled Nesterov produce more cohesive maps, could they also
help Nesterov with raw gradients?

So let’s basically repeat all of the previous section, but don’t apply
the RMS scaling to the gradient.

The base learning rate is N/4 for raw gradients and 1 for gradients
scaled to RMS 0.01. During early exaggeration, each run uses either its
full base rate or one twelfth of it. For the raw gradient those rates
are N/4 and N/48. After exaggeration both runs use their full base rate
and momentum 0.995.

In the smallvis call above, set `scale_grad = FALSE`. Use
`eta = nrow(X) / 4` for the full rate or `eta = "openTSNE"` for the
reduced rate.

Once again we are going to have to look at the embeddings to see if
anything odd appears, but we will reserve most of our scrutiny for
Fashion-MNIST and MNIST. For these six datasets, I include the
RMS-scaled results from part two alongside the raw maps so they’re
easier to compare.

### COIL-20

[![Raw and RMS-scaled Nesterov on COIL-20, colored by
object.](figures/gradient-scaling/coil20-ee-raw-rms.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/coil20-ee-raw-rms.png)

| EE updates | EE rate multiplier | EE momentum | Raw KL | RMS KL | Raw 30-NN (%) | RMS 30-NN (%) |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 1 | 0.995 | 2.434 | **0.378** | 40 | **76** |
| 100 | 1 | 0.9 | 1.811 | 0.382 | 50 | **76** |
| 100 | 1/12 | 0.995 | 0.411 | 0.390 | **75** | **76** |
| 100 | 1/12 | 0.9 | 0.410 | 0.393 | 74 | 75 |
| 250 | 1 | 0.995 | 1.883 | 0.380 | 49 | 75 |
| 250 | 1 | 0.9 | 2.264 | 0.382 | 43 | 75 |
| 250 | 1/12 | 0.995 | 0.409 | 0.382 | 74 | **76** |
| 250 | 1/12 | 0.9 | **0.402** | 0.384 | **75** | 75 |

A pattern that will play out over and over is that not turning down the
learning rate during early exaggeration leads to horrible embeddings. So
bad that even the neighborhood preservation values flag it.

The COIL-20 maps still look fine after turning down the momentum. The
numerical pattern holds across all six datasets in the grid. With raw
gradients, turning down the early learning rate improved both KL and
30-NN overlap in all 24 comparisons. At that reduced rate, dropping
early momentum from 0.995 to 0.9 lowered KL in all 12 comparisons.

### Tasic 2018

[![Raw and RMS-scaled Nesterov on Tasic 2018, colored by cell
cluster.](figures/gradient-scaling/tasic2018pca100-ee-raw-rms.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/tasic2018pca100-ee-raw-rms.png)

| EE updates | EE rate multiplier | EE momentum | Raw KL | RMS KL | Raw 30-NN (%) | RMS 30-NN (%) |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 1 | 0.995 | 3.542 | 1.369 | 29 | **46** |
| 100 | 1 | 0.9 | 2.615 | **1.364** | 38 | **46** |
| 100 | 1/12 | 0.995 | 1.386 | 1.370 | **46** | **46** |
| 100 | 1/12 | 0.9 | **1.363** | 1.372 | **46** | **46** |
| 250 | 1 | 0.995 | 3.779 | 1.382 | 28 | **46** |
| 250 | 1 | 0.9 | 2.758 | 1.366 | 37 | **46** |
| 250 | 1/12 | 0.995 | 1.410 | 1.370 | **46** | **46** |
| 250 | 1/12 | 0.9 | 1.368 | 1.370 | **46** | **46** |

### Fashion-MNIST

[![Raw and RMS-scaled Nesterov on Fashion-MNIST, colored by clothing
class.](figures/gradient-scaling/fashion-ee-raw-rms.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/fashion-ee-raw-rms.png)

The importance of the reduced momentum with the raw gradient is clear in
these plots, just as with RMS-scaling. Look just below and to the right
of the orange trousers in the rightmost column. At both exaggeration
durations, the raw map leaves a small island of mustard-colored sandals
there. In the RMS-scaled map directly below each one, the sandals sit
together.

| EE updates | EE rate multiplier | EE momentum | Raw KL | RMS KL | Raw 30-NN (%) | RMS 30-NN (%) |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 1 | 0.995 | 5.135 | **2.270** | 20 | **32** |
| 100 | 1 | 0.9 | 4.593 | 2.272 | 22 | **32** |
| 100 | 1/12 | 0.995 | 2.288 | 2.276 | **32** | **32** |
| 100 | 1/12 | 0.9 | **2.260** | 2.284 | **32** | **32** |
| 250 | 1 | 0.995 | 5.310 | 2.288 | 19 | **32** |
| 250 | 1 | 0.9 | 4.530 | 2.277 | 22 | **32** |
| 250 | 1/12 | 0.995 | 2.317 | 2.282 | **32** | **32** |
| 250 | 1/12 | 0.9 | 2.268 | 2.277 | **32** | **32** |

### MNIST

[![Raw and RMS-scaled Nesterov on MNIST, colored by
digit.](figures/gradient-scaling/mnist-ee-raw-rms.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/mnist-ee-raw-rms.png)

With raw gradients, once you start using the reduced learning rate,
there isn’t much sign of any broken-up or mixed clusters at either 100
or 250 exaggeration updates.

| EE updates | EE rate multiplier | EE momentum | Raw KL | RMS KL | Raw 30-NN (%) | RMS 30-NN (%) |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 1 | 0.995 | 4.422 | 2.438 | 23 | **33** |
| 100 | 1 | 0.9 | 3.886 | **2.429** | 26 | **33** |
| 100 | 1/12 | 0.995 | 2.455 | 2.462 | **32** | **33** |
| 100 | 1/12 | 0.9 | **2.437** | 2.465 | **32** | **33** |
| 250 | 1 | 0.995 | 4.451 | 2.447 | 23 | **33** |
| 250 | 1 | 0.9 | 3.803 | 2.436 | 26 | **33** |
| 250 | 1/12 | 0.995 | 2.451 | 2.434 | **32** | **33** |
| 250 | 1/12 | 0.9 | 2.444 | 2.437 | **32** | **33** |

### Mammoth

[![Raw and RMS-scaled Nesterov on Mammoth, colored by cluster
ID.](figures/gradient-scaling/mammoth50k-ee-raw-rms.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/mammoth50k-ee-raw-rms.png)

| EE updates | EE rate multiplier | EE momentum | Raw KL | RMS KL | Raw 30-NN (%) | RMS 30-NN (%) |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 1 | 0.995 | 1.614 | 0.608 | 68 | **80** |
| 100 | 1 | 0.9 | 2.838 | **0.607** | 59 | **80** |
| 100 | 1/12 | 0.995 | 0.645 | 0.613 | **80** | **80** |
| 100 | 1/12 | 0.9 | **0.632** | 0.625 | **80** | **80** |
| 250 | 1 | 0.995 | 1.752 | 0.624 | 66 | **80** |
| 250 | 1 | 0.9 | 2.470 | 0.610 | 63 | **80** |
| 250 | 1/12 | 0.995 | 0.692 | 0.613 | **80** | **80** |
| 250 | 1/12 | 0.9 | 0.640 | 0.619 | **80** | **80** |

### 20 Newsgroups

[![Raw and RMS-scaled Nesterov on 20 Newsgroups, colored by
newsgroup.](figures/gradient-scaling/ng20pacmap-ee-raw-rms.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/ng20pacmap-ee-raw-rms.png)

| EE updates | EE rate multiplier | EE momentum | Raw KL | RMS KL | Raw 30-NN (%) | RMS 30-NN (%) |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 1 | 0.995 | 5.842 | 2.212 | 14 | **35** |
| 100 | 1 | 0.9 | 5.482 | 2.164 | 15 | **35** |
| 100 | 1/12 | 0.995 | 2.181 | 2.243 | **35** | **35** |
| 100 | 1/12 | 0.9 | **2.170** | 2.186 | **35** | **35** |
| 250 | 1 | 0.995 | 6.122 | 2.173 | 12 | **35** |
| 250 | 1 | 0.9 | 5.310 | **2.158** | 16 | **35** |
| 250 | 1/12 | 0.995 | 2.173 | 2.225 | **35** | **35** |
| 250 | 1/12 | 0.9 | 2.172 | 2.165 | **35** | **35** |

My takeaway from these results is that:

- without RMS scaling, you MUST reduce the learning rate during early
  exaggeration to stave off disaster.
- once you have done that, reducing the momentum is also always helpful
  for the final KL
- whether you need 100 or 250 iterations of early exaggeration is
  unclear. For RMS gradients, I settled on 250 iterations based on a
  visual inspection. With raw gradients, 100 updates gave lower KL on
  five of the six datasets, but the differences were small.
- visually, either setting seems fine.

### Checking in with the additional datasets

Let’s also look at the Kuzushiji-MNIST and Macosko 2015 (100 PCs)
datasets to see if anything odd appears. It seems pretty clear that we
have a good set of parameters at this point:

- momentum of 0.9 during early exaggeration.
- for raw gradients, use the reduced learning rate during early
  exaggeration.
- for RMS gradients, use the full learning rate during early
  exaggeration.
- 250 iterations of early exaggeration is a good choice for both RMS and
  raw gradients, but we might be able to get away with 100 iterations
  for raw gradients.

Below are the embeddings after 1,000 updates of raw (top row) and
RMS-scaled Nesterov (bottom row). Early exaggeration ends after 100
updates on the left and 250 on the right. In all four panels, momentum
rises from 0.9 to 0.995 when exaggeration ends.

#### Kuzushiji-MNIST

[![Raw and RMS-scaled Nesterov on Kuzushiji-MNIST, colored by character
class.](figures/gradient-scaling/kuzushiji-ee-raw-rms.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/kuzushiji-ee-raw-rms.png)

The two raw maps in the top row look much alike, and the raw KL is
slightly lower with 100 exaggeration updates than with 250 (2.294 versus
2.297). I’d be happy to stop exaggerating at 100 here. The more obvious
visual change is in the RMS maps, where the purple class 4 group near
the bottom looks more cohesive at 250.

| Gradient | EE rate multiplier | KL (100 EE) | 30-NN (100 EE, %) | KL (250 EE) | 30-NN (250 EE, %) |
|:---|---:|---:|---:|---:|---:|
| Raw | 1/12 | **2.294** | **33** | **2.297** | **33** |
| RMS | 1 | **2.294** | **33** | 2.301 | **33** |

#### Macosko 2015 (100 PCs)

[![Raw and RMS-scaled Nesterov on Macosko 2015 (100 PCs), colored by
annotated cell
type.](figures/gradient-scaling/macosko2015pca100-ee-raw-rms.png)](https://jlmelville.github.io/smallvis/package/articles/figures/gradient-scaling/macosko2015pca100-ee-raw-rms.png)

| Gradient | EE rate multiplier | KL (100 EE) | 30-NN (100 EE, %) | KL (250 EE) | 30-NN (250 EE, %) |
|:---|---:|---:|---:|---:|---:|
| Raw | 1/12 | 3.843 | **16** | 3.849 | **16** |
| RMS | 1 | **3.836** | **16** | **3.840** | **16** |

Visually, there’s not really much to choose between the two settings.

With the reduced rate and early momentum 0.9, raw Nesterov gives a
slightly lower KL with 100 exaggeration updates on both datasets. Across
all eight datasets, only COIL-20 gives a lower KL with 250 updates under
this raw schedule.

## Final conclusions

Having now looked at the early exaggeration settings for both
gradient-scaled Nesterov and raw Nesterov, what seemed like a clear
superiority of gradient-scaled Nesterov over raw Nesterov is now
reduced. We were already reducing the raw learning rate during early
exaggeration in part one. What helped here was dropping the early
momentum from 0.995 to 0.9. With 250 exaggeration updates, that roughly
halved the mean absolute gap in KL between raw and RMS-scaled Nesterov
across the six original datasets, from about 0.027 to 0.014.

With 250 exaggeration updates, RMS scaling gave a lower KL than raw
Nesterov on six of eight datasets. If we keep RMS at 250 and shorten
exaggeration to 100 updates for raw Nesterov, RMS still wins on five of
eight. The gap was usually larger when RMS won. RMS scaling also
produced a small visual advantage in Fashion-MNIST. The small island of
sandals sits apart from the other sandals in the raw gradient map, but
rejoins them in the RMS-scaled map. The sandals also stay together in
the DBD map. My advice:

- Nesterov optimization with momentum 0.995 works very well with t-SNE
- You should still use early exaggeration
- You should reduce the momentum to 0.9 during early exaggeration
- RMS scaling the gradient is a good idea
- If you don’t RMS scale the gradient, reduce the learning rate during
  early exaggeration by a factor of \alpha
- If you don’t RMS scale the gradient, you can get away with 100
  iterations of early exaggeration instead of 250
