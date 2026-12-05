# Articles

### Practical guides

Current examples for configuring and running the package.

- [Using
  smallvis](https://jlmelville.github.io/smallvis/package/articles/usage.md):

  Install smallvis, make an embedding, plot it, and inspect the result.

- [Inputs and
  initialization](https://jlmelville.github.io/smallvis/package/articles/inputs.md):

  Choose the input representation, preprocessing, neighborhood size, and
  starting coordinates.

- [Optimization and repeated
  runs](https://jlmelville.github.io/smallvis/package/articles/optimization.md):

  Configure methods and optimizers, use exaggeration, and compare
  repeated starts.

- [Barnes-Hut and native
  acceleration](https://jlmelville.github.io/smallvis/package/articles/barnes-hut.md):

  Run Barnes-Hut embeddings, choose neighbor affinities, and control
  native worker threads.

### Theory and background

Cost functions, spectral methods, datasets, and the motivation for
smallvis.

- [Some
  Theory](https://jlmelville.github.io/smallvis/package/articles/theory.md):

- [Spectral
  Methods](https://jlmelville.github.io/smallvis/package/articles/spectral.md):

- [Datasets](https://jlmelville.github.io/smallvis/package/articles/datasets.md):

- [About
  smallvis](https://jlmelville.github.io/smallvis/package/articles/background.md):

  The motivation for smallvis and notes from earlier stages of its
  development.

### Inputs and initialization

Experiments with preprocessing, neighborhoods, and starting coordinates.

- [Input
  Scaling](https://jlmelville.github.io/smallvis/package/articles/scale.md):
- [PCA and
  Whitening](https://jlmelville.github.io/smallvis/package/articles/pcaw.md):
- [t-SNE Initialization
  Options](https://jlmelville.github.io/smallvis/package/articles/init.md):
- [Averaging Multiple
  Results](https://jlmelville.github.io/smallvis/package/articles/averaging.md):
- [Perplexity](https://jlmelville.github.io/smallvis/package/articles/perplexity.md):
- [Perplexity and Intrinsic Dimensionality:
  Theory](https://jlmelville.github.io/smallvis/package/articles/idp-theory.md):
- [Perplexity and Intrinsic Dimensionality: Application to
  t-SNE](https://jlmelville.github.io/smallvis/package/articles/idp.md):
- [Perplexity and Intrinsic Dimensionality: Non-Global
  Perplexities](https://jlmelville.github.io/smallvis/package/articles/idp-class.md):
- [Multiscale
  perplexities](https://jlmelville.github.io/smallvis/package/articles/msperp.md):
- [Input Normalization in
  SNE](https://jlmelville.github.io/smallvis/package/articles/norm.md):

### Embedding methods

Derivations and experiments with the objectives available in smallvis.

- [SNE](https://jlmelville.github.io/smallvis/package/articles/sne.md):
- [HSSNE](https://jlmelville.github.io/smallvis/package/articles/hssne.md):
- [Dynamic
  HSSNE](https://jlmelville.github.io/smallvis/package/articles/dhssne.md):
- [ft-SNE](https://jlmelville.github.io/smallvis/package/articles/ftsne.md):
- [ABSNE](https://jlmelville.github.io/smallvis/package/articles/absne.md):
- [g-SNE](https://jlmelville.github.io/smallvis/package/articles/gsne.md):
- [Bandwidths](https://jlmelville.github.io/smallvis/package/articles/bandwidths.md):
- [NeRV and
  JSE](https://jlmelville.github.io/smallvis/package/articles/nervjse.md):
- [Metric
  MDS](https://jlmelville.github.io/smallvis/package/articles/mmds.md):
- [Elastic
  Embedding](https://jlmelville.github.io/smallvis/package/articles/ee.md):
- [t-Distributed Elastic
  Embedding](https://jlmelville.github.io/smallvis/package/articles/tee.md):
- [LargeVis](https://jlmelville.github.io/smallvis/package/articles/largevis.md):
- [UMAP](https://jlmelville.github.io/smallvis/package/articles/umap.md):
- [UMAP/t-SNE
  hybrids](https://jlmelville.github.io/smallvis/package/articles/umaptsne.md):

### Optimization

Comparisons of optimizers, exaggeration, and optimization settings.

- [t-SNE
  Optimization](https://jlmelville.github.io/smallvis/package/articles/opt.md):

- [Spectral
  Directions](https://jlmelville.github.io/smallvis/package/articles/specd.md):

- [Conjugate
  Gradient](https://jlmelville.github.io/smallvis/package/articles/cg.md):

- [DBD versus SGD
  methods](https://jlmelville.github.io/smallvis/package/articles/sgd.md):

- [Gradient scaling, momentum and early exaggeration in
  t-SNE](https://jlmelville.github.io/smallvis/package/articles/gradient-scaling.md):

  A comparison of the three choices in Lambert’s t-SNE optimizer.

- [Late
  Exaggeration](https://jlmelville.github.io/smallvis/package/articles/lexagg.md):

- [opt-SNE
  settings](https://jlmelville.github.io/smallvis/package/articles/optsne.md):

### Comparative experiments

PaCMAP, NCVis, and investigations using synthetic datasets.

- [Notes on
  PaCMAP](https://jlmelville.github.io/smallvis/package/articles/pacmap.md):
- [PaCMAP
  Examples](https://jlmelville.github.io/smallvis/package/articles/pacmap-examples.md):
- [PaCMAP Compared to
  UMAP](https://jlmelville.github.io/smallvis/package/articles/pacmap-umap.md):
- [Yet More PaCMAP
  Comparison](https://jlmelville.github.io/smallvis/package/articles/pacmap2.md):
- [Notes on
  NCVis](https://jlmelville.github.io/smallvis/package/articles/ncvis.md):
- [Three Clusters and
  Perplexity](https://jlmelville.github.io/smallvis/package/articles/three-clusters.md):
- [Swiss Roll and
  SNE](https://jlmelville.github.io/smallvis/package/articles/swisssne.md):
