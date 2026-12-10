#ifndef SMALLVIS_FFT_BERNOULLI_H
#define SMALLVIS_FFT_BERNOULLI_H

namespace smallvis {

void fill_umap_gradient_grid(double *out, int nx, int ny, double step,
                             double radius, double a, double b,
                             double stabilization, int workers);

} // namespace smallvis

#endif
